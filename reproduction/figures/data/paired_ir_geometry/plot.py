#!/usr/bin/env python3
"""Compare arm and spacer geometry of inversion-associated IRs."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, RED, panel_label, read, save, plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"
HPRC = "HPRC PAV inversions"
TCGA = "TCGA inversion-compatible BNDs"


def format_bp(value: float) -> str:
    if value >= 1_000_000:
        return f"{value/1_000_000:.1f} Mb"
    if value >= 1_000:
        return f"{value/1_000:.1f} kb"
    return f"{value:.0f} bp"


def main() -> None:
    geometry = read(DATA / "paired_ir_geometry.tsv")
    cohorts = [(HPRC, BLUE), (TCGA, RED)]
    if set(geometry.cohort) != {HPRC, TCGA}:
        raise ValueError("Expected both HPRC and TCGA associated-IR cohorts")
    if (geometry[["mean_arm_length_bp", "spacer_length_bp"]] <= 0).any().any():
        raise ValueError("Log-scale geometry requires positive arm and spacer lengths")

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(12.2, 4.8),
        gridspec_kw={"width_ratios": [1, 1, 1.1]},
    )
    fig.suptitle("IR geometry linked to HPRC inversions and TCGA inversion-compatible BNDs")

    x_min = 10 ** np.floor(np.log10(geometry.mean_arm_length_bp.min()))
    x_max = 10 ** np.ceil(np.log10(geometry.mean_arm_length_bp.max()))
    y_min = 10 ** np.floor(np.log10(geometry.spacer_length_bp.min()))
    y_max = 10 ** np.ceil(np.log10(geometry.spacer_length_bp.max()))

    for ax, (cohort, color), subtitle in zip(
        axes[:2],
        cohorts,
        ["HPRC PAV INV (CHM13v2)", "TCGA inversion-compatible BNDs (hg38)"],
    ):
        part = geometry[geometry.cohort.eq(cohort)]
        ax.scatter(
            part.mean_arm_length_bp,
            part.spacer_length_bp,
            s=14 if cohort == HPRC else 7,
            alpha=0.55 if cohort == HPRC else 0.18,
            color=color,
            linewidths=0,
            rasterized=True,
        )
        arm_median = part.mean_arm_length_bp.median()
        spacer_median = part.spacer_length_bp.median()
        ax.axvline(arm_median, color=color, linestyle="--", linewidth=0.8)
        ax.axhline(spacer_median, color=color, linestyle="--", linewidth=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_min, y_max)
        ax.set_title(f"{subtitle}\nn={len(part):,} unique associated IRs")
        ax.set_xlabel("Mean arm length (bp)")
        ax.text(
            0.04,
            0.96,
            f"Median arm: {format_bp(arm_median)}\nMedian spacer: {format_bp(spacer_median)}",
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=8,
        )
    axes[0].set_ylabel("Spacer length (bp)")
    axes[1].set_yticklabels([])

    box_data = []
    positions = [0.82, 1.18, 1.82, 2.18]
    colors = [BLUE, RED, BLUE, RED]
    for metric in ["mean_arm_length_bp", "spacer_length_bp"]:
        for cohort, _ in cohorts:
            box_data.append(geometry.loc[geometry.cohort.eq(cohort), metric].to_numpy())
    boxplot = axes[2].boxplot(
        box_data,
        positions=positions,
        widths=0.28,
        patch_artist=True,
        showfliers=False,
        whis=(5, 95),
        medianprops={"color": "white", "linewidth": 1.2},
        whiskerprops={"color": "#222222", "linewidth": 0.8},
        capprops={"color": "#222222", "linewidth": 0.8},
    )
    for patch, color in zip(boxplot["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_edgecolor(color)
    axes[2].set_yscale("log")
    axes[2].set_ylim(y_min, y_max)
    axes[2].set(
        title="Distribution comparison",
        ylabel="Length (bp; log scale)",
        xticks=[1, 2],
        xticklabels=["Mean arm", "Spacer"],
    )
    axes[2].legend(
        handles=[Patch(facecolor=BLUE, label="HPRC"), Patch(facecolor=RED, label="TCGA")],
        loc="upper left",
    )
    for position, values in zip(positions, box_data):
        median = float(np.median(values))
        axes[2].text(
            position,
            median/1.45,
            format_bp(median),
            ha="center",
            va="top",
            fontsize=6,
            rotation=90,
        )

    for label, ax in zip(["a", "b", "c"], axes):
        panel_label(ax, label, x=-0.13, y=1.04)
    save(fig, OUT, "paired_ir_geometry_comparison", layout_rect=(0, 0, 1, 0.94))


if __name__ == "__main__":
    main()
