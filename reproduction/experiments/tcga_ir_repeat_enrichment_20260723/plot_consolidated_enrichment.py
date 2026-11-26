#!/usr/bin/env python3
"""Consolidated enrichment figure across genomic context, repeats, and mutations."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


IR_CONTEXT_RESULTS = Path("experiments/t2t_ir_arm_enrichment_20260719/results")
EXP = Path(__file__).resolve().parent
RESULTS = EXP / "results"
PLOTS = RESULTS / "plots"
POSTER = Path("poster_diagrams")

INK = "#1F2937"
AXIS = "#9AA3B2"
GRID = "#E2E8F0"


def apply_theme() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 10,
            "axes.titlesize": 12.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10,
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 9.0,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.edgecolor": AXIS,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "text.color": INK,
            "xtick.color": "#647089",
            "ytick.color": "#647089",
            "savefig.dpi": 600,
            "savefig.bbox": "tight",
            "savefig.facecolor": "white",
        }
    )


def load_consolidated() -> pd.DataFrame:
    context = pd.read_csv(IR_CONTEXT_RESULTS / "t2t_chm13_long_ir.annotation_enrichment.tsv", sep="\t")
    context_perm = pd.read_csv(
        IR_CONTEXT_RESULTS / "t2t_chm13_long_ir.annotation_enrichment_permutation_summary.tsv",
        sep="\t",
    )
    repeats = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment.tsv", sep="\t")
    repeat_perm = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment_permutation_summary.tsv", sep="\t")
    mutation = pd.read_csv(RESULTS / "tcga_mutation_annotation_enrichment.tsv", sep="\t").iloc[0]

    context_labels = {
        "gene_body": ("Genic region", "Are IR arms enriched in genic regions?"),
        "intergenic": ("Intergenic", "Are IR arms enriched in intergenic regions?"),
        "exon": ("Exon", "Are IR arms enriched in exons?"),
        "intron": ("Intron", "Are IR arms enriched in introns?"),
    }
    rows = []
    for annotation, (label, question) in context_labels.items():
        obs = context.loc[context["annotation"].eq(annotation)].iloc[0]
        perm = context_perm.loc[context_perm["annotation"].eq(annotation)].iloc[0]
        rows.append(
            {
                "label": label,
                "group": "Genomic context",
                "comparison": question,
                "observed_fraction": obs["observed_fraction"],
                "expected_fraction": obs["expected_fraction"],
                "fold_enrichment": obs["fold_enrichment"],
                "log2_enrichment": obs["log2_enrichment"],
                "null_p025_log2_enrichment": perm["null_p025_log2_enrichment"],
                "null_p975_log2_enrichment": perm["null_p975_log2_enrichment"],
            }
        )

    repeat_obs = repeats.loc[repeats["annotation"].eq("repeat_any")].iloc[0]
    repeat_null = repeat_perm.loc[repeat_perm["annotation"].eq("repeat_any")].iloc[0]
    rows.append(
        {
            "label": "Repeat regions",
            "group": "RepeatMasker",
            "comparison": "Are IR arms enriched in RepeatMasker regions?",
            "observed_fraction": repeat_obs["observed_fraction"],
            "expected_fraction": repeat_obs["expected_fraction"],
            "fold_enrichment": repeat_obs["fold_enrichment"],
            "log2_enrichment": repeat_obs["log2_enrichment"],
            "null_p025_log2_enrichment": repeat_null["null_p025_log2_enrichment"],
            "null_p975_log2_enrichment": repeat_null["null_p975_log2_enrichment"],
        }
    )

    rows.append(
        {
            "label": "TCGA mutations",
            "group": "Mutation",
            "comparison": "Are TCGA mutation events enriched in lifted IR arms?",
            "observed_fraction": mutation["observed_fraction"],
            "expected_fraction": mutation["expected_fraction"],
            "fold_enrichment": mutation["fold_enrichment"],
            "log2_enrichment": mutation["log2_enrichment"],
            "null_p025_log2_enrichment": np.nan,
            "null_p975_log2_enrichment": np.nan,
        }
    )
    return pd.DataFrame(rows)


def plot(df: pd.DataFrame) -> None:
    color_by_label = {
        "Genic region": ("#5F86B7", "#3F5E86"),
        "Intergenic": ("#8EAF6A", "#617D42"),
        "Exon": ("#C58B4A", "#8A6235"),
        "Intron": ("#6F5AA8", "#514179"),
        "Repeat regions": ("#2E7D6B", "#255F53"),
        "TCGA mutations": ("#B85450", "#7F3E3B"),
    }
    plot_df = df.sort_values("log2_enrichment").copy()
    y = np.arange(len(plot_df))
    colors = []
    edges = []
    for row in plot_df.itertuples(index=False):
        fill, edge = color_by_label[row.label]
        colors.append(fill)
        edges.append(edge)

    fig, ax = plt.subplots(figsize=(9.6, 3.55), dpi=300)
    ax.axvline(0, color=AXIS, linewidth=0.9)
    ax.barh(y, plot_df["log2_enrichment"], color=colors, edgecolor=edges, linewidth=0.75)

    finite_ci = np.isfinite(plot_df["null_p025_log2_enrichment"]) & np.isfinite(
        plot_df["null_p975_log2_enrichment"]
    )
    if finite_ci.any():
        ax.hlines(
            y[finite_ci.to_numpy()],
            plot_df.loc[finite_ci, "null_p025_log2_enrichment"],
            plot_df.loc[finite_ci, "null_p975_log2_enrichment"],
            color=INK,
            linewidth=1.0,
            zorder=4,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(plot_df["comparison"], fontname="Arial", fontsize=7.6)
    ax.set_xlabel("log2 enrichment", fontname="Arial")
    ax.set_title("Consolidated enrichment plot", fontname="Arial", loc="center")
    handles = [
        Patch(facecolor=color_by_label[row.label][0], edgecolor=color_by_label[row.label][1], label=row.label)
        for row in plot_df.itertuples(index=False)
    ]
    handles.append(Line2D([0], [0], color=INK, linewidth=1.0, label="95% circular-shift null"))
    handles.append(Line2D([0], [0], color=AXIS, linewidth=0.9, label="No enrichment"))
    ax.legend(
        handles=handles,
        frameon=False,
        loc="center left",
        bbox_to_anchor=(1.005, 0.5),
        prop={"family": "Arial", "size": 7.4},
    )
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.grid(axis="y", visible=False)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color(AXIS)
    ax.spines["bottom"].set_color(AXIS)
    fig.tight_layout()

    PLOTS.mkdir(parents=True, exist_ok=True)
    POSTER.mkdir(parents=True, exist_ok=True)
    for out_dir in (PLOTS, POSTER):
        fig.savefig(out_dir / "consolidated_ir_mutation_repeat_enrichment.png")
        fig.savefig(out_dir / "consolidated_ir_mutation_repeat_enrichment.pdf")
    plt.close(fig)


def main() -> int:
    apply_theme()
    df = load_consolidated()
    RESULTS.mkdir(parents=True, exist_ok=True)
    df.to_csv(RESULTS / "consolidated_ir_mutation_repeat_enrichment.tsv", sep="\t", index=False)
    plot(df)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
