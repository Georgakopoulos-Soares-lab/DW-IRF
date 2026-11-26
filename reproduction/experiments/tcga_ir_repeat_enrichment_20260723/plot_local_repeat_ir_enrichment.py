#!/usr/bin/env python3
"""Plot local hs1 RepeatMasker enrichment of merged DW-IRF arms."""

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
GREEN = "#82B366"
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


def clean_label(annotation: str) -> str:
    if annotation == "repeat_any":
        return "All repeats"
    text = annotation
    text = text.replace("class_", "")
    text = text.replace("family_", "")
    text = text.replace("__", " / ")
    text = text.replace("_", " ")
    return text


def plot_bar(df: pd.DataFrame, out_prefix: Path, title: str, top_n: int | None = None) -> None:
    plot_df = df.copy()
    plot_df = plot_df[plot_df["log2_enrichment"].map(math.isfinite)].copy()
    if top_n is not None and len(plot_df) > top_n:
        enriched = plot_df.sort_values("log2_enrichment", ascending=False).head(top_n // 2)
        depleted = plot_df.sort_values("log2_enrichment", ascending=True).head(top_n - len(enriched))
        plot_df = pd.concat([depleted, enriched], axis=0).drop_duplicates("annotation")
    plot_df = plot_df.sort_values("log2_enrichment")
    plot_df["label"] = plot_df["annotation"].map(clean_label)
    plot_df["color"] = plot_df["log2_enrichment"].map(lambda x: BLUE if x >= 0 else SLATE)

    fig_h = max(2.8, 0.29 * len(plot_df) + 1.0)
    fig, ax = plt.subplots(figsize=(5.8, fig_h))
    y = range(len(plot_df))
    ax.axvline(0, color=AXIS, linewidth=1.0)
    ax.barh(y, plot_df["log2_enrichment"], color=plot_df["color"], edgecolor=SLATE, linewidth=0.45)
    has_null = {"null_p025_log2_enrichment", "null_p975_log2_enrichment"}.issubset(plot_df.columns)
    if has_null:
        null_df = plot_df[plot_df["null_p025_log2_enrichment"].map(math.isfinite) & plot_df["null_p975_log2_enrichment"].map(math.isfinite)]
        if not null_df.empty:
            ypos = [plot_df.index.get_loc(idx) for idx in null_df.index]
            ax.hlines(
                ypos,
                null_df["null_p025_log2_enrichment"],
                null_df["null_p975_log2_enrichment"],
                color=INK,
                linewidth=1.0,
                zorder=4,
            )
            ax.scatter(null_df["log2_enrichment"], ypos, s=13, color=INK, zorder=5)
    ax.set_yticks(list(y))
    ax.set_yticklabels(plot_df["label"])
    ax.set_xlabel("log2 enrichment of IR-arm coverage")
    ax.set_title(title, loc="center")
    ax.grid(axis="x")
    ax.grid(axis="y", visible=False)
    lim = max(abs(plot_df["log2_enrichment"].min()), abs(plot_df["log2_enrichment"].max()))
    ax.set_xlim(-lim * 1.12, lim * 1.12)
    fig.tight_layout(pad=0.55)
    fig.savefig(out_prefix.with_suffix(".png"))
    fig.savefig(out_prefix.with_suffix(".pdf"))
    plt.close(fig)


def main() -> int:
    PLOTS.mkdir(parents=True, exist_ok=True)
    apply_theme()
    df = pd.read_csv(RESULTS / "hs1_ir_repeat_enrichment.tsv", sep="\t")
    perm_path = RESULTS / "hs1_ir_repeat_enrichment_permutation_summary.tsv"
    if perm_path.exists() and perm_path.stat().st_size > 0:
        perm = pd.read_csv(perm_path, sep="\t")
        df = df.merge(
            perm[
                [
                    "annotation",
                    "null_p025_log2_enrichment",
                    "null_p975_log2_enrichment",
                    "empirical_p_enriched",
                    "empirical_p_depleted",
                ]
            ],
            on="annotation",
            how="left",
        )
    classes = df[df["annotation"].eq("repeat_any") | df["annotation"].str.startswith("class_")].copy()
    families = df[df["annotation"].str.startswith("family_")].copy()
    classes.sort_values("log2_enrichment", ascending=False).to_csv(
        RESULTS / "hs1_ir_repeat_class_enrichment_ranked.tsv", sep="\t", index=False
    )
    families.sort_values("log2_enrichment", ascending=False).to_csv(
        RESULTS / "hs1_ir_repeat_family_enrichment_ranked.tsv", sep="\t", index=False
    )
    plot_bar(classes, PLOTS / "hs1_ir_vs_repeat_classes_log2_enrichment", "IR Arms vs Repeat Classes")
    plot_bar(
        families,
        PLOTS / "hs1_ir_vs_repeat_top_families_log2_enrichment",
        "IR Arms vs Top Repeat Families",
        top_n=24,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
