#!/usr/bin/env python3
"""Summarize non-human T2T primate DW-IRF sweeps and append existing CHM13."""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path


def read_tsv(path: Path):
    with path.open(newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def merge_intervals(intervals):
    if not intervals:
        return 0, []
    intervals = sorted(intervals)
    merged = []
    cur_start, cur_end = intervals[0]
    for start, end in intervals[1:]:
        if start <= cur_end:
            cur_end = max(cur_end, end)
        else:
            merged.append((cur_start, cur_end))
            cur_start, cur_end = start, end
    merged.append((cur_start, cur_end))
    return sum(end - start for start, end in merged), merged


def fmedian(values):
    return float(statistics.median(values)) if values else math.nan


def fmax(values):
    return float(max(values)) if values else math.nan


def compact_path(output_root: Path, species: str, chrom: str) -> Path:
    return output_root / species / "dup_cache_only" / chrom / "tables" / "all_arm1000_contained_filtered_compact.tsv"


def summarize_species(species, assembly, chrom_lengths, output_root: Path):
    genome_bp = sum(chrom_lengths.values())
    n_irs = 0
    arms = []
    spacers = []
    per_chrom_rows = []
    per_chrom_intervals = defaultdict(list)

    for chrom, length in chrom_lengths.items():
        path = compact_path(output_root, species, chrom)
        if not path.exists():
            raise FileNotFoundError(f"Missing compact table for {species} {chrom}: {path}")
        chrom_n = 0
        chrom_arms = []
        chrom_spacers = []
        for row in read_tsv(path):
            chrom_n += 1
            n_irs += 1
            mean_arm = float(row["mean_arm_len"])
            spacer = int(float(row["spacer_len"]))
            arms.append(mean_arm)
            spacers.append(spacer)
            chrom_arms.append(mean_arm)
            chrom_spacers.append(spacer)
            left_start = int(row["left_start"]) - 1
            left_end = int(row["left_end"])
            right_start = int(row["right_start"]) - 1
            right_end = int(row["right_end"])
            per_chrom_intervals[chrom].append((left_start, left_end))
            per_chrom_intervals[chrom].append((right_start, right_end))
        arm_union_bp, _ = merge_intervals(per_chrom_intervals[chrom])
        per_chrom_rows.append(
            {
                "species": species,
                "assembly": assembly,
                "chromosome": chrom,
                "chromosome_bp": length,
                "N_IRs": chrom_n,
                "arm_union_bp": arm_union_bp,
                "arm_coverage_fraction": arm_union_bp / length if length else math.nan,
                "median_arm_bp": fmedian(chrom_arms),
                "max_arm_bp": fmax(chrom_arms),
                "median_spacer_bp": fmedian(chrom_spacers),
                "max_spacer_bp": fmax(chrom_spacers),
            }
        )

    arm_union_bp = sum(row["arm_union_bp"] for row in per_chrom_rows)
    species_row = {
        "species": species,
        "assembly": assembly,
        "genome_bp": genome_bp,
        "N_IRs": n_irs,
        "IRs_per_Gb": n_irs / (genome_bp / 1e9) if genome_bp else math.nan,
        "arm_union_bp": arm_union_bp,
        "arm_coverage_fraction": arm_union_bp / genome_bp if genome_bp else math.nan,
        "median_arm_bp": fmedian(arms),
        "max_arm_bp": fmax(arms),
        "median_spacer_bp": fmedian(spacers),
        "max_spacer_bp": fmax(spacers),
    }
    return species_row, per_chrom_rows, arms, spacers


def summarize_human(human_data_dir: Path, human_summary_tsv: Path):
    chrom_lengths = {}
    for row in read_tsv(human_summary_tsv):
        chrom = row["chrom"]
        if chrom == "chrM":
            continue
        if row["status"] != "ok":
            continue
        chrom_lengths[chrom] = int(row["chrom_size_bp"])
    pseudo_root = human_data_dir.parent.parent
    species = "human"
    per_chrom_rows = []
    n_irs = 0
    arms = []
    spacers = []
    for chrom, length in chrom_lengths.items():
        path = human_data_dir / chrom / "tables" / "all_arm1000_contained_filtered_compact.tsv"
        if not path.exists():
            raise FileNotFoundError(f"Missing existing human compact table: {path}")
        intervals = []
        chrom_arms = []
        chrom_spacers = []
        chrom_n = 0
        for row in read_tsv(path):
            chrom_n += 1
            n_irs += 1
            mean_arm = float(row["mean_arm_len"])
            spacer = int(float(row["spacer_len"]))
            arms.append(mean_arm)
            spacers.append(spacer)
            chrom_arms.append(mean_arm)
            chrom_spacers.append(spacer)
            intervals.append((int(row["left_start"]) - 1, int(row["left_end"])))
            intervals.append((int(row["right_start"]) - 1, int(row["right_end"])))
        arm_union_bp, _ = merge_intervals(intervals)
        per_chrom_rows.append(
            {
                "species": species,
                "assembly": "T2T-CHM13v2.0",
                "chromosome": chrom,
                "chromosome_bp": length,
                "N_IRs": chrom_n,
                "arm_union_bp": arm_union_bp,
                "arm_coverage_fraction": arm_union_bp / length if length else math.nan,
                "median_arm_bp": fmedian(chrom_arms),
                "max_arm_bp": fmax(chrom_arms),
                "median_spacer_bp": fmedian(chrom_spacers),
                "max_spacer_bp": fmax(chrom_spacers),
            }
        )
    genome_bp = sum(chrom_lengths.values())
    arm_union_bp = sum(row["arm_union_bp"] for row in per_chrom_rows)
    species_row = {
        "species": species,
        "assembly": "T2T-CHM13v2.0",
        "genome_bp": genome_bp,
        "N_IRs": n_irs,
        "IRs_per_Gb": n_irs / (genome_bp / 1e9) if genome_bp else math.nan,
        "arm_union_bp": arm_union_bp,
        "arm_coverage_fraction": arm_union_bp / genome_bp if genome_bp else math.nan,
        "median_arm_bp": fmedian(arms),
        "max_arm_bp": fmax(arms),
        "median_spacer_bp": fmedian(spacers),
        "max_spacer_bp": fmax(spacers),
    }
    return species_row, per_chrom_rows, arms, spacers


def write_tsv(path: Path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_distribution(path: Path, distribution):
    rows = []
    for species, values in distribution.items():
        for value in values:
            rows.append({"species": species, "value_bp": value})
    write_tsv(path, rows, ["species", "value_bp"])


def make_plots(out_dir: Path, species_rows, chrom_rows, arm_dist, spacer_dist):
    import matplotlib.pyplot as plt

    plot_dir = out_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    species = [row["species"] for row in species_rows]

    def bar_plot(column, ylabel, filename):
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.bar(species, [float(row[column]) for row in species_rows], color="#446E9B")
        ax.set_ylabel(ylabel)
        ax.tick_params(axis="x", rotation=35)
        fig.tight_layout()
        fig.savefig(plot_dir / filename, dpi=250)
        plt.close(fig)

    bar_plot("arm_coverage_fraction", "IR-arm genome coverage", "ir_arm_genome_coverage.png")
    bar_plot("IRs_per_Gb", "IR calls per Gb", "ir_calls_per_gb.png")

    for dist, xlabel, filename in [
        (arm_dist, "Mean arm length (bp)", "arm_length_distributions.png"),
        (spacer_dist, "Spacer length (bp)", "spacer_length_distributions.png"),
    ]:
        fig, ax = plt.subplots(figsize=(8, 4))
        data = [dist[s] for s in species if dist[s]]
        labels = [s for s in species if dist[s]]
        ax.boxplot(data, labels=labels, showfliers=False)
        ax.set_yscale("log")
        ax.set_ylabel(xlabel)
        ax.tick_params(axis="x", rotation=35)
        fig.tight_layout()
        fig.savefig(plot_dir / filename, dpi=250)
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 5))
    offset = 0
    ticks = []
    labels = []
    for row in chrom_rows:
        x = offset
        ax.scatter(x, row["arm_coverage_fraction"], s=12, color="#446E9B")
        ticks.append(x)
        labels.append(f'{row["species"]}:{row["chromosome"]}')
        offset += 1
    ax.set_ylabel("Chromosome IR-arm coverage")
    ax.set_xticks(ticks[:: max(1, len(ticks) // 24)])
    ax.set_xticklabels(labels[:: max(1, len(labels) // 24)], rotation=90, fontsize=7)
    fig.tight_layout()
    fig.savefig(plot_dir / "chromosome_level_ir_coverage.png", dpi=250)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--nuclear-tsv", type=Path, default=Path("experiments/t2t_primate_dwirf_comparison_20260913/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv"))
    parser.add_argument("--nonhuman-output-root", type=Path, required=True)
    parser.add_argument("--human-data-dir", type=Path, default=Path("experiments/t2t_full_genome_sweep/data"))
    parser.add_argument("--human-summary-tsv", type=Path, default=Path("experiments/t2t_full_genome_sweep/analysis/chromosome_ir_summary.tsv"))
    parser.add_argument("--out-dir", type=Path, default=Path("experiments/t2t_primate_dwirf_comparison_20260913/analysis"))
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()

    chroms = defaultdict(dict)
    assemblies = {}
    for row in read_tsv(args.nuclear_tsv):
        species = row["species"]
        assemblies[species] = row["assembly_version"]
        chroms[species][row["chromosome"]] = int(row["chromosome_length"])

    species_rows = []
    chrom_rows = []
    arm_dist = {}
    spacer_dist = {}
    for species in sorted(chroms):
        species_row, per_chrom_rows, arms, spacers = summarize_species(
            species, assemblies[species], chroms[species], args.nonhuman_output_root
        )
        species_rows.append(species_row)
        chrom_rows.extend(per_chrom_rows)
        arm_dist[species] = arms
        spacer_dist[species] = spacers

    human_row, human_chrom_rows, human_arms, human_spacers = summarize_human(args.human_data_dir, args.human_summary_tsv)
    species_rows.append(human_row)
    chrom_rows.extend(human_chrom_rows)
    arm_dist["human"] = human_arms
    spacer_dist["human"] = human_spacers

    species_fields = [
        "species",
        "assembly",
        "genome_bp",
        "N_IRs",
        "IRs_per_Gb",
        "arm_union_bp",
        "arm_coverage_fraction",
        "median_arm_bp",
        "max_arm_bp",
        "median_spacer_bp",
        "max_spacer_bp",
    ]
    chrom_fields = [
        "species",
        "assembly",
        "chromosome",
        "chromosome_bp",
        "N_IRs",
        "arm_union_bp",
        "arm_coverage_fraction",
        "median_arm_bp",
        "max_arm_bp",
        "median_spacer_bp",
        "max_spacer_bp",
    ]
    write_tsv(args.out_dir / "species_comparative_summary.tsv", species_rows, species_fields)
    write_tsv(args.out_dir / "chromosome_ir_coverage.tsv", chrom_rows, chrom_fields)
    write_distribution(args.out_dir / "arm_length_distribution.tsv", arm_dist)
    write_distribution(args.out_dir / "spacer_length_distribution.tsv", spacer_dist)
    if args.plots:
        make_plots(args.out_dir, species_rows, chrom_rows, arm_dist, spacer_dist)


if __name__ == "__main__":
    main()
