#!/usr/bin/env python3
"""Plot TCGA mutation enrichment in lifted IR arms."""

from __future__ import annotations

import math
from pathlib import Path

import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


EXP = Path(__file__).resolve().parent
RESULTS = EXP / "results"
PLOTS = RESULTS / "plots"

BLUE = "#6C8EBF"
RED = "#B85450"
SLATE = "#647089"
INK = "#1F2937"
MUTED = "#556070"
GRID = "#E2E8F0"
AXIS = "#9AA3B2"
PAGE_BG = "#FFFFFF"


def apply_theme() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 12,
            "axes.titlesize": 14,
            "axes.titleweight": "bold",
            "axes.labelsize": 12,
            "xtick.labelsize": 10.5,
            "ytick.labelsize": 10.5,
            "figure.facecolor": PAGE_BG,
            "axes.facecolor": PAGE_BG,
            "axes.edgecolor": AXIS,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "text.color": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": GRID,
            "grid.linewidth": 0.8,
            "savefig.dpi": 600,
            "savefig.bbox": "tight",
            "savefig.facecolor": PAGE_BG,
        }
    )


def main() -> int:
    apply_theme()
    PLOTS.mkdir(parents=True, exist_ok=True)
    overall = pd.read_csv(RESULTS / "tcga_mutation_annotation_enrichment.tsv", sep="\t").iloc[0]
    by_cancer = pd.read_csv(RESULTS / "tcga_mutation_annotation_enrichment_by_cancer.tsv", sep="\t")
    plot_df = by_cancer[["cancer", "log2_enrichment", "mutation_events_total"]].copy()
    plot_df = plot_df.sort_values("log2_enrichment")
    plot_df["label"] = plot_df["cancer"].str.replace("TCGA-", "", regex=False)
    plot_df["color"] = plot_df["log2_enrichment"].map(lambda x: BLUE if x >= 0 else SLATE)

    fig_h = max(5.0, 0.22 * len(plot_df) + 1.25)
    fig, ax = plt.subplots(figsize=(5.8, fig_h))
    y = range(len(plot_df))
    ax.axvline(0, color=AXIS, linewidth=1.0)
    ax.axvline(float(overall["log2_enrichment"]), color=RED, linewidth=1.15, alpha=0.9)
    ax.barh(y, plot_df["log2_enrichment"], color=plot_df["color"], edgecolor=SLATE, linewidth=0.45)
    ax.set_yticks(list(y))
    ax.set_yticklabels(plot_df["label"])
    ax.set_xlabel("log2 enrichment of mutation events in IR arms")
    ax.set_title("TCGA Mutations vs IR Arms", loc="center")
    ax.grid(axis="x")
    ax.grid(axis="y", visible=False)
    lim = max(abs(plot_df["log2_enrichment"].min()), abs(plot_df["log2_enrichment"].max()), abs(float(overall["log2_enrichment"])))
    ax.set_xlim(-lim * 1.18, lim * 1.18)
    ax.text(
        float(overall["log2_enrichment"]),
        len(plot_df) - 0.2,
        "All TCGA",
        color=RED,
        ha="left",
        va="bottom",
        fontsize=9.5,
    )
    fig.tight_layout(pad=0.55)
    fig.savefig(PLOTS / "tcga_mutations_vs_ir_arms_log2_enrichment.png")
    fig.savefig(PLOTS / "tcga_mutations_vs_ir_arms_log2_enrichment.pdf")

    positive = int((by_cancer["log2_enrichment"] > 0).sum())
    total = int(len(by_cancer))
    summary = {
        "overall_log2_enrichment": float(overall["log2_enrichment"]),
        "overall_fold_enrichment": float(overall["fold_enrichment"]),
        "mutation_events_total": int(overall["mutation_events_total"]),
        "mutation_events_in_ir_arms": int(overall["mutation_events_in_annotation"]),
        "positive_cancer_labels": positive,
        "cancer_labels_total": total,
    }
    pd.DataFrame([summary]).to_csv(RESULTS / "tcga_mutation_ir_plot_summary.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
