#!/usr/bin/env python3
"""Build CHM13 rows from the existing human catalogue and arm-union results."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[3]
BUNDLE = Path(__file__).resolve().parent
CHROMOSOME_SUMMARY = ROOT / "reproduction/figures/data/ir_catalog/data/chromosome_summary.tsv"
TOTAL_STATS = ROOT / "reproduction/figures/data/ir_coverage/data/t2t_total_stats.tsv"
CATALOGUE_ROOT = ROOT / "experiments/t2t_full_genome_sweep/data"
ASSEMBLY = "T2T-CHM13v2.0"


def exact_median_from_histogram(histogram: np.ndarray, total: int) -> float:
    targets = [(total - 1) // 2, total // 2]
    cumulative = np.cumsum(histogram, dtype=np.int64)
    values = [int(np.searchsorted(cumulative, target + 1)) for target in targets]
    return (sum(values) / 2.0) / 2.0


def add_histogram(histogram: np.ndarray, values: np.ndarray) -> np.ndarray:
    chunk_histogram = np.bincount(values)
    if len(chunk_histogram) > len(histogram):
        histogram = np.pad(histogram, (0, len(chunk_histogram) - len(histogram)))
    histogram[: len(chunk_histogram)] += chunk_histogram
    return histogram


def read_expected_total_calls() -> int:
    with TOTAL_STATS.open() as handle:
        stats = dict(csv.reader(handle, delimiter="\t"))
    return int(stats["original_ir_calls"])


def main() -> None:
    BUNDLE.joinpath("data").mkdir(parents=True, exist_ok=True)
    summary = pd.read_csv(CHROMOSOME_SUMMARY, sep="\t")
    summary = summary[(summary.status == "ok") & (summary.chrom != "chrM")].copy()

    histogram = np.zeros(0, dtype=np.int64)
    observed_calls = 0
    chromosome_rows = []
    for row in summary.itertuples(index=False):
        table = (
            CATALOGUE_ROOT
            / row.chrom
            / "tables/all_arm1000_contained_filtered_compact.tsv"
        )
        chromosome_calls = 0
        minimum_arm = None
        for chunk in pd.read_csv(
            table,
            sep="\t",
            usecols=["min_arm_len", "mean_arm_len"],
            chunksize=500_000,
        ):
            mean_twice = np.rint(chunk.mean_arm_len.to_numpy() * 2).astype(np.int64)
            histogram = add_histogram(histogram, mean_twice)
            chromosome_calls += len(chunk)
            chunk_minimum = int(chunk.min_arm_len.min())
            minimum_arm = (
                chunk_minimum if minimum_arm is None else min(minimum_arm, chunk_minimum)
            )
        if chromosome_calls != int(row.n_retained_calls):
            raise ValueError(
                f"{row.chrom}: read {chromosome_calls} calls, expected {row.n_retained_calls}"
            )
        if minimum_arm is None or minimum_arm < 1000:
            raise ValueError(f"{row.chrom}: invalid retained-arm minimum {minimum_arm}")
        observed_calls += chromosome_calls

        bed = ROOT / row.arm_union_bed
        with bed.open() as handle:
            union_intervals = sum(1 for line in handle if line.strip())
        chromosome_rows.append(
            {
                "species": "human",
                "assembly": ASSEMBLY,
                "chromosome": row.chrom,
                "chromosome_length_bp": int(row.chrom_size_bp),
                "N_IRs": chromosome_calls,
                "arm_union_bp": int(row.ir_arm_union_bp_excluding_spacers),
                "arm_coverage_fraction": float(
                    row.ir_arm_union_pct_chr_excluding_spacers
                )
                / 100,
                "arm_coverage_percent": float(
                    row.ir_arm_union_pct_chr_excluding_spacers
                ),
                "arm_union_intervals": union_intervals,
            }
        )

    expected_calls = read_expected_total_calls()
    if observed_calls != expected_calls:
        raise ValueError(f"Read {observed_calls} human calls, expected {expected_calls}")
    genome_bp = sum(row["chromosome_length_bp"] for row in chromosome_rows)
    arm_union_bp = sum(row["arm_union_bp"] for row in chromosome_rows)
    genome_row = {
        "species": "human",
        "assembly": ASSEMBLY,
        "genome_bp": genome_bp,
        "N_IRs": observed_calls,
        "IRs_per_Gb": observed_calls / (genome_bp / 1e9),
        "arm_union_bp": arm_union_bp,
        "arm_coverage_fraction": arm_union_bp / genome_bp,
        "arm_coverage_percent": 100 * arm_union_bp / genome_bp,
        "median_arm_bp": exact_median_from_histogram(histogram, observed_calls),
    }

    pd.DataFrame(chromosome_rows).to_csv(
        BUNDLE / "data/human.chromosome_arm_coverage.tsv", sep="\t", index=False
    )
    pd.DataFrame([genome_row]).to_csv(
        BUNDLE / "data/human.genome_summary.tsv", sep="\t", index=False
    )
    validation = {
        "species": "human",
        "assembly": ASSEMBLY,
        "source": "existing T2T-CHM13v2 DW-IRF catalogue and merged arm-union BEDs",
        "human_dwirf_rerun": False,
        "expected_calls": expected_calls,
        "observed_calls": observed_calls,
        "chromosomes": len(chromosome_rows),
        "genome_bp": genome_bp,
        "arm_union_bp": arm_union_bp,
        "arm_union_excludes_spacers": True,
        "overlapping_arm_bases_counted_once": True,
    }
    (BUNDLE / "data/human.validation.json").write_text(
        json.dumps(validation, indent=2) + "\n"
    )
    print(json.dumps(genome_row, sort_keys=True))


if __name__ == "__main__":
    main()
