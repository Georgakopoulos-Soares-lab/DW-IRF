#!/usr/bin/env python3
"""Summarize primary per-call IR substrate/geometry results."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


EXP = Path(__file__).resolve().parents[1]
BY_CHROM = EXP / "results/by_chrom"
SUMMARY = EXP / "results/summary"
PLOTS = SUMMARY / "plots"
FILE_PATTERN = "*.ir_substrate_summary.tsv.gz"

METRICS = ["mean_arm_len", "spacer_len", "identity", "indel_pct", "distance_to_centromere_bp"]
TAG_COLS = [
    "satellite_supported",
    "satellite_dominated",
    "same_family_te_supported",
    "same_subfamily_te_supported",
    "opposite_orientation_te_pair",
    "inverted_segdup_supported",
    "repeat_poor",
    "asymmetric",
]
USECOLS = [
    "ir_id",
    "chrom",
    "mean_arm_len",
    "spacer_len",
    "identity",
    "indel_pct",
    "distance_to_centromere_bp",
    "genic_intergenic_status",
    "repeat_fraction_L",
    "repeat_fraction_R",
    "satellite_fraction_L",
    "satellite_fraction_R",
    "segdup_fraction_L",
    "segdup_fraction_R",
    "inverted_segdup_fraction_L",
    "inverted_segdup_fraction_R",
    "shared_class_score",
    "shared_family_score",
    "shared_subfamily_score",
    *TAG_COLS,
    "primary_class_t25",
    "primary_class_t50",
    "primary_class_t75",
]

INK = "#1F2937"
AXIS = "#9AA3B2"
GRID = "#E2E8F0"
PALETTE = {
    "Satellite-dominated": "#2E7D6B",
    "Inverted segmental duplication": "#5F86B7",
    "Same-subfamily TE-dominated": "#6F5AA8",
    "Composite repeat": "#C58B4A",
    "Asymmetric repeat-associated": "#B85450",
    "Repeat-poor": "#8EAF6A",
    "Other/unclassified": "#8FA097",
}


def apply_theme() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 10,
            "axes.titlesize": 12.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.4,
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


def read_all() -> pd.DataFrame:
    frames = []
    for path in sorted(BY_CHROM.glob(FILE_PATTERN)):
        frames.append(pd.read_csv(path, sep="\t", usecols=USECOLS))
    return pd.concat(frames, ignore_index=True)


def bootstrap_ci(values: np.ndarray, rng: np.random.Generator, n_boot: int = 500) -> tuple[float, float]:
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.nan, np.nan
    if values.size > 200_000:
        values = rng.choice(values, size=200_000, replace=False)
    meds = []
    for _ in range(n_boot):
        sample = rng.choice(values, size=values.size, replace=True)
        meds.append(float(np.median(sample)))
    return float(np.quantile(meds, 0.025)), float(np.quantile(meds, 0.975))


def summarize_geometry(df: pd.DataFrame, class_col: str) -> pd.DataFrame:
    rng = np.random.default_rng(1)
    rows = []
    for substrate_class, sub in df.groupby(class_col, dropna=False):
        for metric in METRICS:
            values = pd.to_numeric(sub[metric], errors="coerce").to_numpy(dtype=float)
            finite = values[np.isfinite(values)]
            lo, hi = bootstrap_ci(finite, rng)
            rows.append(
                {
                    "class_column": class_col,
                    "primary_class": substrate_class,
                    "metric": metric,
                    "n": int(finite.size),
                    "median": float(np.median(finite)) if finite.size else np.nan,
                    "mean": float(np.mean(finite)) if finite.size else np.nan,
                    "bootstrap_p025_median": lo,
                    "bootstrap_p975_median": hi,
                }
            )
    return pd.DataFrame(rows)


def write_tables(df: pd.DataFrame) -> None:
    SUMMARY.mkdir(parents=True, exist_ok=True)
    for class_col in ["primary_class_t25", "primary_class_t50", "primary_class_t75"]:
        counts = (
            df[class_col]
            .value_counts(dropna=False)
            .rename_axis("primary_class")
            .reset_index(name="ir_calls")
        )
        counts["fraction"] = counts["ir_calls"] / len(df)
        counts.to_csv(SUMMARY / f"{class_col}.counts.tsv", sep="\t", index=False)
        summarize_geometry(df, class_col).to_csv(
            SUMMARY / f"{class_col}.geometry_medians_bootstrap.tsv",
            sep="\t",
            index=False,
        )

    tag_rows = []
    for tag in TAG_COLS:
        n = int(df[tag].sum())
        tag_rows.append({"tag": tag, "ir_calls": n, "fraction": n / len(df)})
    pd.DataFrame(tag_rows).to_csv(SUMMARY / "nonexclusive_evidence_tag_counts.tsv", sep="\t", index=False)

    chrom_counts = (
        df.groupby(["chrom", "primary_class_t50"])
        .size()
        .rename("ir_calls")
        .reset_index()
    )
    chrom_counts.to_csv(SUMMARY / "primary_class_t50.by_chromosome_counts.tsv", sep="\t", index=False)
    genic_counts = (
        df.groupby(["genic_intergenic_status", "primary_class_t50"])
        .size()
        .rename("ir_calls")
        .reset_index()
    )
    genic_counts.to_csv(SUMMARY / "primary_class_t50.by_genic_status_counts.tsv", sep="\t", index=False)

    composition_cols = [
        "repeat_fraction_L",
        "repeat_fraction_R",
        "satellite_fraction_L",
        "satellite_fraction_R",
        "segdup_fraction_L",
        "segdup_fraction_R",
        "inverted_segdup_fraction_L",
        "inverted_segdup_fraction_R",
        "shared_class_score",
        "shared_family_score",
        "shared_subfamily_score",
    ]
    df.groupby("primary_class_t50")[composition_cols].median().reset_index().to_csv(
        SUMMARY / "primary_class_t50.composition_medians.tsv",
        sep="\t",
        index=False,
    )


def plot_counts(df: pd.DataFrame) -> None:
    PLOTS.mkdir(parents=True, exist_ok=True)
    counts = df["primary_class_t50"].value_counts().sort_values()
    fig, ax = plt.subplots(figsize=(8.0, 3.1), dpi=300)
    colors = [PALETTE.get(label, "#8FA097") for label in counts.index]
    ax.barh(np.arange(len(counts)), counts.values, color=colors, edgecolor="#647089", linewidth=0.6)
    ax.set_yticks(np.arange(len(counts)))
    ax.set_yticklabels(counts.index)
    ax.set_xlabel("IR calls")
    ax.set_title("IR substrate class counts, 50% threshold", loc="center")
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(PLOTS / "primary_class_t50_counts.png")
    fig.savefig(PLOTS / "primary_class_t50_counts.pdf")
    plt.close(fig)


def plot_metric_box(df: pd.DataFrame, metric: str, ylabel: str, out_name: str, log10: bool = False) -> None:
    rng = np.random.default_rng(2)
    samples = []
    labels = []
    ordered = df["primary_class_t50"].value_counts().index.tolist()
    for label in ordered:
        values = pd.to_numeric(df.loc[df["primary_class_t50"].eq(label), metric], errors="coerce").to_numpy(dtype=float)
        values = values[np.isfinite(values)]
        if log10:
            values = values[values > 0]
            values = np.log10(values)
        if values.size > 80_000:
            values = rng.choice(values, size=80_000, replace=False)
        samples.append(values)
        labels.append(label)
    fig, ax = plt.subplots(figsize=(9.2, 3.4), dpi=300)
    bp = ax.boxplot(samples, tick_labels=labels, patch_artist=True, showfliers=False)
    for patch, label in zip(bp["boxes"], labels):
        patch.set_facecolor(PALETTE.get(label, "#8FA097"))
        patch.set_edgecolor("#647089")
        patch.set_alpha(0.88)
    for key in ["whiskers", "caps", "medians"]:
        for artist in bp[key]:
            artist.set_color(INK)
            artist.set_linewidth(0.9)
    ax.set_ylabel(ylabel)
    ax.set_title(out_name.replace("_", " "), loc="center")
    ax.tick_params(axis="x", rotation=35)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(PLOTS / f"{out_name}.png")
    fig.savefig(PLOTS / f"{out_name}.pdf")
    plt.close(fig)


def write_readme(df: pd.DataFrame, unit_label: str, clustering_note: str) -> None:
    counts = df["primary_class_t50"].value_counts()
    median_geom = df.groupby("primary_class_t50")[METRICS].median()
    composition_cols = [
        "repeat_fraction_L",
        "repeat_fraction_R",
        "satellite_fraction_L",
        "satellite_fraction_R",
        "inverted_segdup_fraction_L",
        "inverted_segdup_fraction_R",
        "shared_subfamily_score",
    ]
    comp = df.groupby("primary_class_t50")[composition_cols].median()
    tag_counts = {tag: int(df[tag].sum()) for tag in TAG_COLS}
    chrom_top = (
        df.groupby(["chrom", "primary_class_t50"])
        .size()
        .rename("n")
        .reset_index()
        .sort_values(["chrom", "n"], ascending=[True, False])
        .groupby("chrom")
        .head(1)
    )
    closest = median_geom["distance_to_centromere_bp"].sort_values().index[0]
    longest = median_geom["mean_arm_len"].sort_values(ascending=False).index[0]
    shortest_spacer = median_geom["spacer_len"].sort_values().index[0]
    highest_identity = median_geom["identity"].sort_values(ascending=False).index[0]

    def pct(n: int) -> str:
        return f"{n / len(df):.3%}"

    lines = [
        "# IR substrate geometry summary",
        "",
        f"This summary uses {unit_label} as the unit of analysis.",
        "Arms are treated separately for all composition fractions.",
        "",
        "## Current scope",
        "",
        "- Included: RepeatMasker class/family/subfamily composition, CenSat satellite coverage, SEDEF segmental duplication coverage, inverted SEDEF-pair evidence, genic/intergenic status, centromere distance, arm/spacer geometry, identity, indel percent.",
        "- Primary classes were assigned at 25%, 50%, and 75% thresholds; the main plots use 50%.",
        "- Mappability-adjusted regression is not run yet because no mappability track is present locally in this experiment.",
        f"- {clustering_note}",
        "",
        "## Basic observations",
        "",
        f"- Total analyzed containment-filtered IR calls: {len(df):,}.",
        f"- At the 50% threshold, most calls are `Composite repeat`: {counts.get('Composite repeat', 0):,} ({pct(counts.get('Composite repeat', 0))}).",
        f"- `Satellite-dominated` calls are {counts.get('Satellite-dominated', 0):,} ({pct(counts.get('Satellite-dominated', 0))}) and are the class closest to centromeres by median distance ({median_geom.loc['Satellite-dominated', 'distance_to_centromere_bp']:,.0f} bp).",
        f"- `Same-subfamily TE-dominated` calls are {counts.get('Same-subfamily TE-dominated', 0):,} ({pct(counts.get('Same-subfamily TE-dominated', 0))}) and have the highest median arm identity ({median_geom.loc['Same-subfamily TE-dominated', 'identity']:.3f}%).",
        f"- `Inverted segmental duplication` calls are rare ({counts.get('Inverted segmental duplication', 0):,}; {pct(counts.get('Inverted segmental duplication', 0))}) but have the longest median arm length ({median_geom.loc['Inverted segmental duplication', 'mean_arm_len']:,.0f} bp) and high median identity ({median_geom.loc['Inverted segmental duplication', 'identity']:.3f}%).",
        f"- `Satellite-dominated` calls have the shortest median spacers ({median_geom.loc['Satellite-dominated', 'spacer_len']:,.0f} bp); large-spacer calls are mainly composite or same-subfamily TE-associated.",
        f"- Nonexclusive evidence is common: same-family TE support appears in {tag_counts['same_family_te_supported']:,} calls ({pct(tag_counts['same_family_te_supported'])}), and opposite-orientation TE-pair support appears in {tag_counts['opposite_orientation_te_pair']:,} calls ({pct(tag_counts['opposite_orientation_te_pair'])}).",
        f"- Repeat-poor calls are extremely rare by this definition: {counts.get('Repeat-poor', 0):,} calls ({pct(counts.get('Repeat-poor', 0))}).",
        "",
        "These results support the working claim that long IR calls are repeat-rich but heterogeneous: satellite, TE, segmental-duplication, composite, and repeat-poor substrates do not have the same geometry distributions.",
        "",
        "## Quick extrema at 50% threshold",
        "",
        f"- Longest median arm class: {longest} ({median_geom.loc[longest, 'mean_arm_len']:,.0f} bp).",
        f"- Shortest median spacer class: {shortest_spacer} ({median_geom.loc[shortest_spacer, 'spacer_len']:,.0f} bp).",
        f"- Highest median identity class: {highest_identity} ({median_geom.loc[highest_identity, 'identity']:.3f}%).",
        f"- Closest median centromere-distance class: {closest} ({median_geom.loc[closest, 'distance_to_centromere_bp']:,.0f} bp).",
        "",
        "## Median composition at 50% threshold",
        "",
        "| primary class | repeat L | repeat R | satellite L | satellite R | inverted segdup L | inverted segdup R | shared subfamily |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for label, row in comp.iterrows():
        lines.append(
            f"| {label} | {row['repeat_fraction_L']:.3f} | {row['repeat_fraction_R']:.3f} | "
            f"{row['satellite_fraction_L']:.3f} | {row['satellite_fraction_R']:.3f} | "
            f"{row['inverted_segdup_fraction_L']:.3f} | {row['inverted_segdup_fraction_R']:.3f} | "
            f"{row['shared_subfamily_score']:.3f} |"
        )
    lines.extend(
        [
            "",
            "## Dominant class by chromosome",
            "",
            "| chromosome | dominant 50% primary class | IR calls |",
            "|---|---|---:|",
        ]
    )
    for row in chrom_top.itertuples(index=False):
        lines.append(f"| {row.chrom} | {row.primary_class_t50} | {row.n:,} |")
    lines.extend(
        [
            "",
            "## 50% primary class counts",
            "",
        ]
    )
    for label, n in counts.items():
        lines.append(f"- {label}: {n:,} ({n / len(df):.3%})")
    lines.extend(
        [
            "",
            "## Key output tables",
            "",
            "- `primary_class_t50.counts.tsv`",
            "- `primary_class_t50.geometry_medians_bootstrap.tsv`",
            "- `nonexclusive_evidence_tag_counts.tsv`",
            "- `primary_class_t50.by_chromosome_counts.tsv`",
            "- `primary_class_t50.by_genic_status_counts.tsv`",
            "- `primary_class_t50.composition_medians.tsv`",
        ]
    )
    (SUMMARY / "README.md").write_text("\n".join(lines) + "\n")


def main() -> int:
    global BY_CHROM, SUMMARY, PLOTS, FILE_PATTERN
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=BY_CHROM)
    parser.add_argument("--out-dir", type=Path, default=SUMMARY)
    parser.add_argument("--file-pattern", default=FILE_PATTERN)
    parser.add_argument(
        "--unit-label",
        default="each containment-filtered DW-IRF call",
    )
    parser.add_argument(
        "--clustering-note",
        default="80% reciprocal-overlap locus clustering is summarized separately under `results/summary/locus80_representative_calls`.",
    )
    args = parser.parse_args()
    BY_CHROM = args.input_dir
    SUMMARY = args.out_dir
    PLOTS = SUMMARY / "plots"
    FILE_PATTERN = args.file_pattern
    apply_theme()
    df = read_all()
    write_tables(df)
    plot_counts(df)
    plot_metric_box(df, "mean_arm_len", "log10 mean arm length (bp)", "mean_arm_length_by_primary_class_log10", True)
    plot_metric_box(df, "spacer_len", "log10 spacer length (bp)", "spacer_length_by_primary_class_log10", True)
    plot_metric_box(df, "identity", "identity (%)", "identity_by_primary_class", False)
    plot_metric_box(df, "indel_pct", "indel (%)", "indel_pct_by_primary_class", False)
    write_readme(df, args.unit_label, args.clustering_note)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
