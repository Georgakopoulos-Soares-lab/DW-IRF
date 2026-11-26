#!/usr/bin/env python3
"""Create IR-style enrichment plots for mutation and repeat analyses."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


EXP = Path(__file__).resolve().parent
RESULTS = EXP / "results"
PLOTS = RESULTS / "plots"
POSTER = Path("poster_diagrams")
TCGA_TISSUE_MAP = EXP / "tcga_tissue_type_mapping.tsv"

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
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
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


def repeat_label(annotation: str) -> str:
    if annotation == "repeat_any":
        return "All repeats"
    text = annotation
    text = text.replace("class_", "")
    text = text.replace("family_", "")
    text = text.replace("__", " / ")
    text = text.replace("_", " ")
    return text


def save_plot(fig: plt.Figure, name: str) -> None:
    PLOTS.mkdir(parents=True, exist_ok=True)
    POSTER.mkdir(parents=True, exist_ok=True)
    for out_dir in (PLOTS, POSTER):
        fig.savefig(out_dir / f"{name}.png")
        fig.savefig(out_dir / f"{name}.pdf")


def plot_vertical_enrichment(
    df: pd.DataFrame,
    *,
    label_col: str,
    value_col: str,
    title: str,
    ylabel: str,
    out_name: str,
    p025_col: str | None = None,
    p975_col: str | None = None,
    figsize: tuple[float, float] = (9.2, 3.25),
    positive_color: str = "#6C8EBF",
    negative_color: str = "#8FA097",
    edge_color: str = "#647089",
    xtick_size: float = 7.4,
    rotation: float = 48.0,
    show_shift_null_legend: bool = False,
) -> None:
    plot_df = df[np.isfinite(df[value_col])].copy().sort_values(value_col, ascending=False)
    if plot_df.empty:
        return
    x = np.arange(len(plot_df))
    colors = [positive_color if value >= 0 else negative_color for value in plot_df[value_col]]
    fig, ax = plt.subplots(figsize=figsize, dpi=300)
    ax.axhline(0, color=AXIS, linewidth=0.9)
    ax.bar(x, plot_df[value_col], color=colors, edgecolor=edge_color, linewidth=0.7)
    if p025_col and p975_col and {p025_col, p975_col}.issubset(plot_df.columns):
        finite_ci = np.isfinite(plot_df[p025_col]) & np.isfinite(plot_df[p975_col])
        if finite_ci.any():
            ax.vlines(
                x[finite_ci.to_numpy()],
                plot_df.loc[finite_ci, p025_col],
                plot_df.loc[finite_ci, p975_col],
                color=INK,
                linewidth=1.0,
            )
    ax.set_xticks(x)
    ax.set_xticklabels(
        plot_df[label_col],
        fontname="Arial",
        fontsize=xtick_size,
        rotation=rotation,
        ha="right",
        rotation_mode="anchor",
    )
    ax.set_ylabel(ylabel, fontname="Arial")
    ax.set_title(title, fontname="Arial", loc="center")
    if show_shift_null_legend:
        ax.legend(
            handles=[
                Line2D(
                    [0],
                    [0],
                    color=INK,
                    linewidth=1.0,
                    label="95% confidence interval for circular-shifted null model",
                )
            ],
            frameon=False,
            loc="upper right",
            prop={"family": "Arial", "size": 7.4},
        )
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.grid(axis="x", visible=False)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color(AXIS)
    ax.spines["bottom"].set_color(AXIS)
    fig.tight_layout()
    save_plot(fig, out_name)
    plt.close(fig)


def tissue_mutation_enrichment() -> pd.DataFrame:
    by_cancer = pd.read_csv(RESULTS / "tcga_mutation_annotation_enrichment_by_cancer.tsv", sep="\t")
    overall = pd.read_csv(RESULTS / "tcga_mutation_annotation_enrichment.tsv", sep="\t").iloc[0]
    tissue_map = pd.read_csv(TCGA_TISSUE_MAP, sep="\t")
    code_to_tissue = dict(zip(tissue_map["code"], tissue_map["tissue"], strict=True))
    df = by_cancer.copy()
    df["code"] = df["cancer"].str.replace("TCGA-", "", regex=False)
    df["tissue"] = df["code"].map(code_to_tissue)
    missing = sorted(df.loc[df["tissue"].isna(), "code"].unique())
    if missing:
        raise ValueError(f"Missing TCGA tissue-type mapping for: {', '.join(missing)}")

    grouped = (
        df.groupby("tissue", as_index=False)
        .agg(
            annotation=("annotation", "first"),
            mutation_events_total=("mutation_events_total", "sum"),
            mutation_events_in_annotation=("mutation_events_in_annotation", "sum"),
            members=("code", lambda values: "+".join(sorted(values))),
        )
        .copy()
    )
    grouped["observed_fraction"] = grouped["mutation_events_in_annotation"] / grouped["mutation_events_total"]
    grouped["expected_fraction"] = float(overall["expected_fraction"])
    grouped["fold_enrichment"] = grouped["observed_fraction"] / grouped["expected_fraction"]
    grouped["log2_enrichment"] = grouped["fold_enrichment"].map(math.log2)
    grouped["label"] = grouped["tissue"]
    grouped = grouped.sort_values("log2_enrichment", ascending=False)
    grouped.to_csv(RESULTS / "tcga_mutation_annotation_enrichment_by_tissue.tsv", sep="\t", index=False)
    return grouped


def mutation_plot() -> None:
    plot_df = tissue_mutation_enrichment()
    plot_vertical_enrichment(
        plot_df,
        label_col="label",
        value_col="log2_enrichment",
        title="TCGA mutation enrichment plot in IR arms by tissue type",
        ylabel="log2 enrichment",
        out_name="tcga_mutation_ir_enrichment_by_tissue_ir_style",
        figsize=(10.8, 3.15),
        positive_color="#B85450",
        negative_color="#9AA67B",
        edge_color="#7F4B4A",
        xtick_size=7.0,
        rotation=50.0,
    )


def repeat_class_plot() -> None:
    obs = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment.tsv", sep="\t")
    perm = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment_permutation_summary.tsv", sep="\t")
    plot_df = obs[obs["annotation"].eq("repeat_any") | obs["annotation"].str.startswith("class_")].copy()
    plot_df = plot_df.merge(
        perm[["annotation", "null_p025_log2_enrichment", "null_p975_log2_enrichment"]],
        on="annotation",
        how="left",
    )
    plot_df["label"] = plot_df["annotation"].map(repeat_label)
    plot_vertical_enrichment(
        plot_df,
        label_col="label",
        value_col="log2_enrichment",
        p025_col="null_p025_log2_enrichment",
        p975_col="null_p975_log2_enrichment",
        title="IR enrichment plot in repeat classes",
        ylabel="log2 enrichment",
        out_name="t2t_ir_repeat_class_enrichment_ir_style",
        figsize=(8.8, 3.0),
        positive_color="#2E7D6B",
        negative_color="#8FA097",
        edge_color="#3D6F67",
        xtick_size=7.7,
        rotation=42.0,
        show_shift_null_legend=True,
    )


def repeat_family_plot() -> None:
    families = pd.read_csv(RESULTS / "hs1_ir_repeat_family_enrichment_ranked.tsv", sep="\t").copy()
    enriched = families.sort_values("log2_enrichment", ascending=False).head(12)
    depleted = families.sort_values("log2_enrichment", ascending=True).head(6)
    plot_df = pd.concat([depleted, enriched], axis=0).drop_duplicates("annotation")
    plot_df["label"] = plot_df["annotation"].map(repeat_label)
    plot_vertical_enrichment(
        plot_df,
        label_col="label",
        value_col="log2_enrichment",
        title="IR enrichment plot in repeat families",
        ylabel="log2 enrichment",
        out_name="t2t_ir_repeat_family_enrichment_ir_style",
        figsize=(10.4, 3.2),
        positive_color="#6F5AA8",
        negative_color="#A48F7A",
        edge_color="#605781",
        xtick_size=6.7,
        rotation=55.0,
    )


def main() -> int:
    apply_theme()
    mutation_plot()
    repeat_class_plot()
    repeat_family_plot()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
