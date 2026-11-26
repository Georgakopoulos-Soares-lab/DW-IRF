#!/usr/bin/env python3
"""Create manuscript-style enrichment plots from the paper rerun outputs."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "analysis"))

from figure_style import COLORS, FIGURE_WIDTHS, apply_paper_theme, clean_axes, save_figure


EXP = Path(__file__).resolve().parent
RESULTS = EXP / "results"
PLOTS = RESULTS / "plots"
PAPER = REPO_ROOT / "paper_figures" / "enrichment"


CONTEXT_LABELS = {
    "gene_body": "Gene body",
    "exon": "Exon",
    "intron": "Intron",
    "intergenic": "Intergenic",
}


def repeat_label(annotation: str) -> str:
    if annotation == "repeat_any":
        return "All repeats"
    text = annotation.replace("class_", "").replace("family_", "")
    text = text.replace("__", " / ")
    text = text.replace("_", " ")
    return text


def save_both(fig: plt.Figure, name: str) -> None:
    save_figure(fig, PAPER / name)
    save_figure(fig, PLOTS / name)


def merge_nulls(
    observed: pd.DataFrame,
    nulls: pd.DataFrame,
    *,
    key: str = "annotation",
) -> pd.DataFrame:
    keep = [
        key,
        "null_p025_log2_enrichment",
        "null_p975_log2_enrichment",
        "empirical_p_enriched",
        "empirical_p_depleted",
    ]
    return observed.merge(nulls[keep], on=key, how="left")


def p_for_direction(row: pd.Series) -> float:
    if row["log2_enrichment"] >= 0:
        return float(row["empirical_p_enriched"])
    return float(row["empirical_p_depleted"])


def format_p(value: float) -> str:
    if not math.isfinite(value):
        return "NA"
    if value <= 0.001:
        return "<0.001"
    return f"{value:.3f}"


def colors_for_values(values: pd.Series, positive: str) -> list[str]:
    return [
        positive if value >= 0 else COLORS["depletion_gray_green"]
        for value in values
    ]


def horizontal_enrichment_plot(
    df: pd.DataFrame,
    *,
    label_col: str,
    title: str,
    output_name: str,
    positive_color: str,
    width: float,
    row_height: float = 0.26,
    min_height: float = 2.2,
    xlim: tuple[float, float] | None = None,
) -> None:
    plot_df = df[np.isfinite(df["log2_enrichment"])].copy()
    plot_df = plot_df.sort_values("log2_enrichment", ascending=True)
    plot_df["direction_p"] = plot_df.apply(p_for_direction, axis=1)
    plot_df.to_csv(RESULTS / f"{output_name}.plotted_data.tsv", sep="\t", index=False)

    y = np.arange(len(plot_df))
    height = max(min_height, 0.85 + row_height * len(plot_df))
    fig, ax = plt.subplots(figsize=(width, height), dpi=300)

    ax.axvline(0, color=COLORS["axis"], linewidth=0.85, zorder=1)
    ax.barh(
        y,
        plot_df["log2_enrichment"],
        color=colors_for_values(plot_df["log2_enrichment"], positive_color),
        edgecolor=COLORS["ink"],
        linewidth=0.35,
        height=0.64,
        zorder=3,
    )

    finite_null = np.isfinite(plot_df["null_p025_log2_enrichment"]) & np.isfinite(
        plot_df["null_p975_log2_enrichment"]
    )
    if finite_null.any():
        ax.hlines(
            y[finite_null.to_numpy()],
            plot_df.loc[finite_null, "null_p025_log2_enrichment"],
            plot_df.loc[finite_null, "null_p975_log2_enrichment"],
            color=COLORS["ink"],
            linewidth=1.05,
            zorder=4,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(plot_df[label_col])
    ax.set_xlabel("log2 enrichment")
    ax.set_title(title, loc="center", pad=6)
    if xlim:
        ax.set_xlim(*xlim)
    clean_axes(ax, grid_axis="x")
    ax.legend(
        handles=[
            Line2D(
                [0],
                [0],
                color=COLORS["ink"],
                linewidth=1.05,
                label="95% circular-shift null interval",
            ),
            Line2D([0], [0], color=COLORS["axis"], linewidth=0.85, label="No enrichment"),
        ],
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.28),
        ncol=2,
        fontsize=6.9,
    )
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save_both(fig, output_name)
    plt.close(fig)


def genomic_context_plot() -> pd.DataFrame:
    observed = pd.read_csv(RESULTS / "t2t_chm13_ir_arms.annotation_enrichment.tsv", sep="\t")
    nulls = pd.read_csv(
        RESULTS / "t2t_chm13_ir_arms.annotation_enrichment_permutation_summary.tsv",
        sep="\t",
    )
    df = merge_nulls(observed, nulls)
    df["label"] = df["annotation"].map(CONTEXT_LABELS)
    horizontal_enrichment_plot(
        df,
        label_col="label",
        title="Merged IR-arm enrichment by genomic context",
        output_name="genomic_context_enrichment",
        positive_color=COLORS["intergenic_green"],
        width=FIGURE_WIDTHS["single"],
        row_height=0.34,
        min_height=2.35,
        xlim=(-1.18, 0.75),
    )
    return df


def repeat_class_plot() -> pd.DataFrame:
    observed = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment.tsv", sep="\t")
    nulls = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment_permutation_summary.tsv", sep="\t")
    df = observed[
        observed["annotation"].eq("repeat_any")
        | observed["annotation"].str.startswith("class_")
    ].copy()
    df = merge_nulls(df, nulls)
    df["label"] = df["annotation"].map(repeat_label)
    horizontal_enrichment_plot(
        df,
        label_col="label",
        title="Merged IR-arm enrichment by RepeatMasker class",
        output_name="repeat_class_enrichment",
        positive_color=COLORS["repeat_teal"],
        width=FIGURE_WIDTHS["medium"],
        row_height=0.23,
        min_height=4.15,
        xlim=(-3.05, 2.75),
    )
    return df


def repeat_family_plot() -> pd.DataFrame:
    observed = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment.tsv", sep="\t")
    nulls = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment_permutation_summary.tsv", sep="\t")
    families = observed[observed["annotation"].str.startswith("family_")].copy()
    enriched = families.sort_values("log2_enrichment", ascending=False).head(10)
    depleted = families.sort_values("log2_enrichment", ascending=True).head(8)
    df = pd.concat([depleted, enriched], axis=0).drop_duplicates("annotation")
    df = merge_nulls(df, nulls)
    df["label"] = df["annotation"].map(repeat_label)
    horizontal_enrichment_plot(
        df,
        label_col="label",
        title="Selected RepeatMasker family enrichments",
        output_name="repeat_family_enrichment_selected",
        positive_color=COLORS["repeat_teal"],
        width=FIGURE_WIDTHS["medium"],
        row_height=0.24,
        min_height=4.55,
        xlim=(-3.95, 2.9),
    )
    return df


def combined_overview_plot(context: pd.DataFrame, classes: pd.DataFrame) -> None:
    context_keep = context[context["annotation"].isin(["gene_body", "exon", "intergenic"])].copy()
    context_keep["group"] = "Genomic context"
    repeat_keep = classes[classes["annotation"].isin(["repeat_any", "class_Satellite", "class_LINE"])].copy()
    repeat_keep["group"] = "RepeatMasker"
    df = pd.concat([context_keep, repeat_keep], axis=0, ignore_index=True)
    df["label"] = df["label"].replace({"All repeats": "RepeatMasker"})
    df = df.sort_values("log2_enrichment", ascending=True)
    df.to_csv(RESULTS / "combined_enrichment_overview.plotted_data.tsv", sep="\t", index=False)

    color_by_group = {
        "Genomic context": COLORS["intergenic_green"],
        "RepeatMasker": COLORS["repeat_teal"],
    }
    y = np.arange(len(df))
    fig, ax = plt.subplots(figsize=(FIGURE_WIDTHS["medium"], 2.7), dpi=300)
    ax.axvline(0, color=COLORS["axis"], linewidth=0.85, zorder=1)
    ax.barh(
        y,
        df["log2_enrichment"],
        color=[color_by_group[row.group] for row in df.itertuples(index=False)],
        edgecolor=COLORS["ink"],
        linewidth=0.35,
        height=0.62,
        zorder=3,
    )
    ax.hlines(
        y,
        df["null_p025_log2_enrichment"],
        df["null_p975_log2_enrichment"],
        color=COLORS["ink"],
        linewidth=1.05,
        zorder=4,
    )
    ax.set_yticks(y)
    ax.set_yticklabels(df["label"])
    ax.set_xlabel("log2 enrichment")
    ax.set_title("Enrichment overview", loc="center", pad=6)
    ax.set_xlim(-1.25, 2.75)
    clean_axes(ax, grid_axis="x")
    ax.legend(
        handles=[
            Patch(facecolor=COLORS["intergenic_green"], edgecolor=COLORS["ink"], label="Genomic context"),
            Patch(facecolor=COLORS["repeat_teal"], edgecolor=COLORS["ink"], label="RepeatMasker"),
            Line2D([0], [0], color=COLORS["ink"], linewidth=1.05, label="95% circular-shift null interval"),
        ],
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.27),
        ncol=3,
        fontsize=6.9,
    )
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    save_both(fig, "combined_enrichment_overview")
    plt.close(fig)


def main() -> int:
    apply_paper_theme()
    RESULTS.mkdir(parents=True, exist_ok=True)
    PLOTS.mkdir(parents=True, exist_ok=True)
    PAPER.mkdir(parents=True, exist_ok=True)

    context = genomic_context_plot()
    classes = repeat_class_plot()
    repeat_family_plot()
    combined_overview_plot(context, classes)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
