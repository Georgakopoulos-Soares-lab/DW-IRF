#!/usr/bin/env python3
"""Compute T2T IR arm-union coverage after excluding spacers below 1 kb."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


REPO_ROOT = Path(__file__).resolve().parents[2]
INPUT_ROOT = REPO_ROOT / "experiments/t2t_full_genome_sweep/data"
CHROM_SIZES = REPO_ROOT / "data/t2t_hs1/hs1.chrom.sizes.txt"
OUT_ROOT = Path(__file__).resolve().parent / "results"
PLOT_DIR = OUT_ROOT / "plots"
SPACER_MIN_BP = 1000
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def read_chrom_sizes(path: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with path.open() as handle:
        for line in handle:
            if not line.strip():
                continue
            chrom, size = line.rstrip("\n").split("\t")[:2]
            sizes[chrom] = int(size)
    return sizes


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals.sort()
    merged = [intervals[0]]
    for start, end in intervals[1:]:
        cur_start, cur_end = merged[-1]
        if start <= cur_end:
            if end > cur_end:
                merged[-1] = (cur_start, end)
        else:
            merged.append((start, end))
    return merged


def interval_bp(intervals: list[tuple[int, int]]) -> int:
    return sum(end - start for start, end in intervals)


def as_int(value: str) -> int:
    return int(round(float(value)))


def read_chrom_ir_table(chrom: str) -> tuple[int, int, list[tuple[int, int]]]:
    table = INPUT_ROOT / chrom / "tables/all_arm1000_contained_filtered_compact.tsv"
    if not table.exists():
        raise FileNotFoundError(table)

    total = 0
    retained = 0
    intervals: list[tuple[int, int]] = []
    required = {"left_start", "left_end", "right_start", "right_end", "spacer_len"}

    with table.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{table} is missing columns: {sorted(missing)}")

        for row in reader:
            total += 1
            spacer_len = float(row["spacer_len"])
            if spacer_len < SPACER_MIN_BP:
                continue

            retained += 1
            left_start = as_int(row["left_start"]) - 1
            left_end = as_int(row["left_end"])
            right_start = as_int(row["right_start"]) - 1
            right_end = as_int(row["right_end"])
            if left_start < left_end:
                intervals.append((left_start, left_end))
            if right_start < right_end:
                intervals.append((right_start, right_end))

    return total, retained, intervals


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def save_bar_plot(rows: list[dict[str, object]], total_pct: float) -> None:
    chroms = [str(row["chrom"]) for row in rows]
    pct = [float(row["arm_union_pct_chrom"]) for row in rows]

    fig, ax = plt.subplots(figsize=(13.5, 5.8))
    bars = ax.bar(chroms, pct, color="#3376a6", edgecolor="#1d4664", linewidth=0.45)
    ax.axhline(total_pct, color="#b24745", linewidth=1.3, linestyle="--", label=f"Genome total: {total_pct:.3f}%")
    ax.set_title("T2T IR Arm-Union Coverage by Chromosome (Spacer >= 1 kb)", pad=12)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("Arm-union coverage (% of chromosome)")
    ax.set_ylim(0, max(pct + [total_pct]) * 1.14)
    ax.grid(axis="y", color="#d4d8dd", linewidth=0.8, alpha=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper right")
    for bar, value in zip(bars, pct):
        if value >= 1:
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                bar.get_height() + 0.15,
                f"{value:.1f}",
                ha="center",
                va="bottom",
                fontsize=8,
                rotation=90,
            )
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "t2t_ir_arm_union_coverage_spacer_ge1kb_by_chrom.png", dpi=220)
    fig.savefig(PLOT_DIR / "t2t_ir_arm_union_coverage_spacer_ge1kb_by_chrom.pdf")
    plt.close(fig)


def save_total_plot(total_row: dict[str, object]) -> None:
    pct = float(total_row["total_arm_union_pct_genome"])
    fig, ax = plt.subplots(figsize=(4.6, 5.4))
    ax.bar(["Genome"], [pct], color="#3376a6", edgecolor="#1d4664", linewidth=0.6, width=0.55)
    ax.set_title("T2T IR Arm-Union Coverage (Spacer >= 1 kb)", pad=12)
    ax.set_ylabel("Arm-union coverage (% of genome)")
    ax.set_ylim(0, max(1.0, pct * 1.25))
    ax.grid(axis="y", color="#d4d8dd", linewidth=0.8, alpha=0.8)
    ax.set_axisbelow(True)
    ax.text(0, pct + max(0.05, pct * 0.025), f"{pct:.3f}%", ha="center", va="bottom", fontsize=11)
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "t2t_ir_arm_union_coverage_spacer_ge1kb_total.png", dpi=220)
    fig.savefig(PLOT_DIR / "t2t_ir_arm_union_coverage_spacer_ge1kb_total.pdf")
    plt.close(fig)


def main() -> None:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    sizes = read_chrom_sizes(CHROM_SIZES)

    by_chrom: list[dict[str, object]] = []
    total_size = 0
    total_calls = 0
    retained_calls = 0
    total_union_bp = 0

    for chrom in CHROMS:
        chrom_size = sizes[chrom]
        n_total, n_retained, intervals = read_chrom_ir_table(chrom)
        merged = merge_intervals(intervals)
        union_bp = interval_bp(merged)
        removed = n_total - n_retained
        pct = 100 * union_bp / chrom_size
        by_chrom.append(
            {
                "assembly": "T2T-CHM13v2.0/hs1",
                "repeat_type": "inverted_repeat",
                "spacer_min_bp": SPACER_MIN_BP,
                "chrom": chrom,
                "chrom_size_bp": chrom_size,
                "input_calls_all_spacers": n_total,
                "retained_calls_spacer_ge1kb": n_retained,
                "removed_calls_spacer_lt1kb": removed,
                "arm_union_bp": union_bp,
                "arm_union_pct_chrom": f"{pct:.6f}",
            }
        )
        total_size += chrom_size
        total_calls += n_total
        retained_calls += n_retained
        total_union_bp += union_bp

    total_pct = 100 * total_union_bp / total_size
    total_row = {
        "assembly": "T2T-CHM13v2.0/hs1",
        "repeat_type": "inverted_repeat",
        "spacer_min_bp": SPACER_MIN_BP,
        "included_chromosomes": ",".join(CHROMS),
        "total_chrom_size_bp": total_size,
        "input_calls_all_spacers": total_calls,
        "retained_calls_spacer_ge1kb": retained_calls,
        "removed_calls_spacer_lt1kb": total_calls - retained_calls,
        "total_arm_union_bp": total_union_bp,
        "total_arm_union_pct_genome": f"{total_pct:.6f}",
    }

    by_chrom_fields = [
        "assembly",
        "repeat_type",
        "spacer_min_bp",
        "chrom",
        "chrom_size_bp",
        "input_calls_all_spacers",
        "retained_calls_spacer_ge1kb",
        "removed_calls_spacer_lt1kb",
        "arm_union_bp",
        "arm_union_pct_chrom",
    ]
    total_fields = [
        "assembly",
        "repeat_type",
        "spacer_min_bp",
        "included_chromosomes",
        "total_chrom_size_bp",
        "input_calls_all_spacers",
        "retained_calls_spacer_ge1kb",
        "removed_calls_spacer_lt1kb",
        "total_arm_union_bp",
        "total_arm_union_pct_genome",
    ]
    write_tsv(OUT_ROOT / "t2t_ir_arm_union_coverage_spacer_ge1kb_by_chrom.tsv", by_chrom, by_chrom_fields)
    write_tsv(OUT_ROOT / "t2t_ir_arm_union_coverage_spacer_ge1kb_total.tsv", [total_row], total_fields)
    save_bar_plot(by_chrom, total_pct)
    save_total_plot(total_row)

    metadata = {
        "input_root": str(INPUT_ROOT),
        "chrom_sizes": str(CHROM_SIZES),
        "output_root": str(OUT_ROOT),
        "spacer_filter": "spacer_len >= 1000 bp",
        "coverage_definition": "union of left and right IR arm intervals only; spacers are excluded",
        "included_chromosomes": CHROMS,
    }
    (OUT_ROOT / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")

    print(
        f"Retained {retained_calls:,}/{total_calls:,} IR calls; "
        f"arm union {total_union_bp:,}/{total_size:,} bp = {total_pct:.6f}%"
    )


if __name__ == "__main__":
    main()
