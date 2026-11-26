#!/usr/bin/env python3
"""Plot genome-wide IR-arm coverage with T2T CenSat centromere positions."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd

os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(Path.cwd() / ".cache"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


CHROM_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def chrom_key(chrom: str) -> tuple[int, str]:
    if chrom in CHROM_ORDER:
        return (CHROM_ORDER.index(chrom), chrom)
    return (len(CHROM_ORDER), chrom)


def read_sizes(path: Path) -> dict[str, int]:
    sizes = {}
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, size = line.rstrip("\n").split("\t")[:2]
            if chrom in CHROM_ORDER:
                sizes[chrom] = int(size)
    return dict(sorted(sizes.items(), key=lambda kv: chrom_key(kv[0])))


def active_hor_centers(censat_bed: Path, sizes: dict[str, int]) -> pd.DataFrame:
    rows = []
    with censat_bed.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, start_text, end_text, name, rgb = fields[0], fields[1], fields[2], fields[3], fields[8]
            if chrom not in sizes:
                continue
            if not name.startswith("hor_") or rgb != "250,0,0":
                continue
            start = int(start_text)
            end = int(end_text)
            if end > start:
                rows.append((chrom, start, end, end - start, name))
    if not rows:
        raise ValueError(f"No active HOR rows found in {censat_bed}")
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "length_bp", "name"])
    out_rows = []
    for chrom, group in df.groupby("chrom", sort=False):
        length_sum = int(group["length_bp"].sum())
        weighted_center = int(
            round((((group["start"] + group["end"]) / 2.0) * group["length_bp"]).sum() / length_sum)
        )
        out_rows.append(
            {
                "chrom": chrom,
                "centromere_position_bp": weighted_center,
                "active_hor_min_start": int(group["start"].min()),
                "active_hor_max_end": int(group["end"].max()),
                "active_hor_bp": length_sum,
                "active_hor_segments": int(len(group)),
                "method": "length_weighted_midpoint_of_CenSat_active_HOR_rgb_250_0_0",
            }
        )
    return pd.DataFrame(out_rows).sort_values("chrom", key=lambda s: s.map(lambda x: chrom_key(x)[0]))


def plot_coverage_with_centromeres(
    binned_coverage: Path,
    genome_sizes: Path,
    censat_bed: Path,
    out_prefix: Path,
) -> None:
    sizes = read_sizes(genome_sizes)
    bins = pd.read_csv(binned_coverage, sep="\t")
    bins = bins[bins["chrom"].isin(sizes)]
    centers = active_hor_centers(censat_bed, sizes)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    centers.to_csv(Path(f"{out_prefix}.centromere_positions.tsv"), sep="\t", index=False)

    offsets = {}
    tick_positions = []
    tick_labels = []
    offset = 0
    for chrom, size in sizes.items():
        offsets[chrom] = offset
        offset += size
        tick_positions.append(offset)
        tick_labels.append(chrom.replace("chr", ""))

    bins = bins.copy()
    bins["x"] = bins.apply(
        lambda row: offsets[row["chrom"]] + (row["bin_start"] + row["bin_end"]) / 2.0,
        axis=1,
    )
    centers["x"] = centers.apply(lambda row: offsets[row["chrom"]] + row["centromere_position_bp"], axis=1)

    fig, ax = plt.subplots(figsize=(7.2, 2.75), dpi=300)
    for idx, (chrom, chrom_offset) in enumerate(offsets.items()):
        chrom_end = chrom_offset + sizes[chrom]
        if idx % 2 == 0:
            ax.axvspan(chrom_offset, chrom_end, color="#F7F9FC", zorder=0)
    for i, row in enumerate(centers.itertuples(index=False)):
        ax.axvline(
            row.x,
            color="#D92D20",
            linewidth=0.65,
            alpha=0.38,
            label="Centromere" if i == 0 else None,
            zorder=1,
        )
    ax.plot(bins["x"], bins["ir_arm_fraction"] * 100.0, color="#6C8EBF", linewidth=0.85, zorder=4)
    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels, rotation=0, ha="center", fontname="Arial", fontsize=5.8)
    ax.set_xlim(0, offset)
    ax.set_ylabel("IR-arm coverage (%)", fontname="Arial")
    ax.set_xlabel("Chromosome", fontname="Arial")
    ax.set_title("Genome-wide merged IR-arm coverage with centromeres", fontname="Arial", loc="center")
    ax.grid(axis="y", color="#E2E8F0", linewidth=0.6)
    ax.legend(frameon=False, loc="upper right", prop={"family": "Arial", "size": 8})
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#9AA3B2")
    ax.spines["bottom"].set_color("#9AA3B2")
    fig.tight_layout()
    fig.savefig(Path(f"{out_prefix}.png"), dpi=600)
    fig.savefig(Path(f"{out_prefix}.pdf"))
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binned-coverage", required=True, type=Path)
    parser.add_argument("--genome-sizes", required=True, type=Path)
    parser.add_argument("--censat-bed", required=True, type=Path)
    parser.add_argument("--out-prefix", required=True, type=Path)
    args = parser.parse_args()
    plot_coverage_with_centromeres(
        args.binned_coverage,
        args.genome_sizes,
        args.censat_bed,
        args.out_prefix,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
