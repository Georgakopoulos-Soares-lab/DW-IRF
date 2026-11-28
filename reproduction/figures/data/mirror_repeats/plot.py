#!/usr/bin/env python3
"""Plot T2T mirror-repeat arm coverage and arm-length/spacer geometry."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, CHROMS, ORANGE, annotate_bars, read, save, plt

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"


def main() -> None:
    # Arm union coverage merges overlapping left/right mirror-repeat arms per chromosome.
    chrom = read(DATA / "by_chrom.tsv").set_index("chrom").reindex(CHROMS).reset_index()
    fig, ax = plt.subplots(figsize=(10.5, 4.4)); x = np.arange(len(chrom))
    bars = ax.bar(x, chrom.arm_union_pct_chrom, color=BLUE)
    ax.set(ylabel="Chromosome covered by mirror arms (%)", xticks=x,
           xticklabels=[c.replace("chr", "") for c in chrom.chrom])
    annotate_bars(ax, bars, ".3f")
    save(fig, OUT, "coverage_by_chrom")

    total = read(DATA / "total.tsv").iloc[0]
    fig, ax = plt.subplots(figsize=(4.5, 4.1))
    bars = ax.bar(["CHM13v2"], [total.total_arm_union_pct_genome], color=ORANGE)
    ax.set_ylabel("Genome covered by mirror arms (%)"); annotate_bars(ax, bars, ".4f")
    save(fig, OUT, "coverage_total")

    # Each point is one retained mirror repeat; both axes are logarithmic.
    points = read(DATA / "arm_vs_spacer.tsv")
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    ax.scatter(points.mean_arm_len, points.spacer_len.clip(lower=1), s=2, alpha=0.16, color=BLUE, linewidths=0)
    ax.set(xscale="log", yscale="log", xlabel="Mean arm length (bp)",
           ylabel="Spacer length (bp; zero displayed at 1)")
    save(fig, OUT, "arm_length_vs_spacer")


if __name__ == "__main__":
    main()
