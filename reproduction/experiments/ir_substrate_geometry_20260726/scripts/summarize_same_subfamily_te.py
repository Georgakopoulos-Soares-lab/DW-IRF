#!/usr/bin/env python3
"""Detailed substrate summary for Same-subfamily TE-dominated IRs."""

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
SUMMARY = EXP / "results/summary/same_subfamily_te_dominated"
PLOTS = SUMMARY / "plots"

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
    "shared_class_score",
    "shared_family_score",
    "shared_subfamily_score",
    "best_shared_te_family",
    "best_shared_te_family_fraction",
    "best_shared_te_subfamily",
    "best_shared_te_subfamily_fraction",
    "primary_class_t50",
]

METRICS = ["mean_arm_len", "spacer_len", "identity", "indel_pct", "distance_to_centromere_bp"]

INK = "#1F2937"
AXIS = "#9AA3B2"
GRID = "#E2E8F0"
COLORS = ["#6F5AA8", "#C58B4A", "#2E7D6B", "#5F86B7", "#B85450", "#8EAF6A", "#8FA097"]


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


def split_family(label: str) -> tuple[str, str]:
    label = "" if pd.isna(label) else str(label)
    if "/" in label:
        rep_class, rep_family = label.split("/", 1)
    else:
        rep_class, rep_family = label, ""
    return rep_class or "unknown_label", rep_family or "unknown_family"


def read_te_calls(input_dir: Path, pattern: str) -> pd.DataFrame:
    frames = []
    for path in sorted(input_dir.glob(pattern)):
        df = pd.read_csv(path, sep="\t", usecols=USECOLS)
        df = df[df["primary_class_t50"].eq("Same-subfamily TE-dominated")].copy()
        if df.empty:
            continue
        split = df["best_shared_te_family"].apply(split_family)
        df["best_shared_te_class"] = [x[0] for x in split]
        df["best_shared_te_family_name"] = [x[1] for x in split]
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=USECOLS)


def bootstrap_ci(values: np.ndarray, rng: np.random.Generator, n_boot: int = 300) -> tuple[float, float]:
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.nan, np.nan
    if values.size > 150_000:
        values = rng.choice(values, size=150_000, replace=False)
    meds = np.empty(n_boot, dtype=float)
    for i in range(n_boot):
        meds[i] = np.median(rng.choice(values, size=values.size, replace=True))
    return float(np.quantile(meds, 0.025)), float(np.quantile(meds, 0.975))


def summarize_groups(df: pd.DataFrame, group_col: str, out_name: str) -> pd.DataFrame:
    rng = np.random.default_rng(11)
    rows = []
    total = len(df)
    for label, sub in df.groupby(group_col, dropna=False):
        base = {
            group_col: label,
            "ir_calls": int(len(sub)),
            "fraction_of_same_subfamily_te": len(sub) / total if total else np.nan,
            "chromosomes_present": int(sub["chrom"].nunique()),
            "genic_fraction": float(sub["genic_intergenic_status"].eq("genic").mean()),
            "median_best_shared_te_family_fraction": float(sub["best_shared_te_family_fraction"].median()),
            "median_best_shared_te_subfamily_fraction": float(sub["best_shared_te_subfamily_fraction"].median()),
            "median_shared_subfamily_score": float(sub["shared_subfamily_score"].median()),
        }
        for metric in METRICS:
            vals = pd.to_numeric(sub[metric], errors="coerce").to_numpy(dtype=float)
            finite = vals[np.isfinite(vals)]
            lo, hi = bootstrap_ci(finite, rng)
            base[f"median_{metric}"] = float(np.median(finite)) if finite.size else np.nan
            base[f"median_{metric}_bootstrap_p025"] = lo
            base[f"median_{metric}_bootstrap_p975"] = hi
        rows.append(base)
    out = pd.DataFrame(rows).sort_values(["ir_calls", group_col], ascending=[False, True])
    out.to_csv(SUMMARY / out_name, sep="\t", index=False)
    return out


def read_te_composition_ids(input_dir: Path, pattern: str) -> set[str]:
    ids: set[str] = set()
    for path in sorted(input_dir.glob(pattern)):
        df = pd.read_csv(path, sep="\t", usecols=["ir_id", "primary_class_t50"])
        ids.update(df.loc[df["primary_class_t50"].eq("Same-subfamily TE-dominated"), "ir_id"].astype(str))
    return ids


def summarize_composition(input_dir: Path, composition_dir: Path, pattern: str, ids: set[str]) -> None:
    if not ids:
        return
    rows = []
    for path in sorted(composition_dir.glob(pattern)):
        chrom_comp = pd.read_csv(path, sep="\t")
        chrom_comp = chrom_comp[chrom_comp["ir_id"].astype(str).isin(ids)]
        if chrom_comp.empty:
            continue
        rows.append(chrom_comp)
    if not rows:
        return
    comp = pd.concat(rows, ignore_index=True)
    total_ids = len(ids)
    for system in ["repeat_class", "repeat_family", "repeat_subfamily"]:
        sub = comp[comp["system"].eq(system)].copy()
        if sub.empty:
            continue
        table = (
            sub.groupby("label")
            .agg(
                ir_calls_with_label=("ir_id", "nunique"),
                median_fraction_L=("fraction_L", "median"),
                median_fraction_R=("fraction_R", "median"),
                median_shared_min_fraction=("shared_min_fraction", "median"),
                mean_shared_min_fraction=("shared_min_fraction", "mean"),
            )
            .reset_index()
            .sort_values(["ir_calls_with_label", "median_shared_min_fraction"], ascending=[False, False])
        )
        table["fraction_of_same_subfamily_te_calls"] = table["ir_calls_with_label"] / total_ids
        table.to_csv(SUMMARY / f"cooccurring_{system}_composition.tsv", sep="\t", index=False)


def plot_top_counts(table: pd.DataFrame, label_col: str, title: str, out_name: str, top_n: int = 20) -> None:
    PLOTS.mkdir(parents=True, exist_ok=True)
    plot_df = table.head(top_n).iloc[::-1]
    fig_h = max(3.2, 0.22 * len(plot_df) + 1.0)
    fig, ax = plt.subplots(figsize=(7.4, fig_h), dpi=300)
    colors = [COLORS[i % len(COLORS)] for i in range(len(plot_df))]
    ax.barh(np.arange(len(plot_df)), plot_df["ir_calls"].to_numpy(), color=colors, edgecolor="#647089", linewidth=0.5)
    ax.set_yticks(np.arange(len(plot_df)))
    ax.set_yticklabels(plot_df[label_col].astype(str))
    ax.set_xlabel("Same-subfamily TE-dominated IR calls")
    ax.set_title(title, loc="center")
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(PLOTS / f"{out_name}.png")
    fig.savefig(PLOTS / f"{out_name}.pdf")
    plt.close(fig)


def plot_metric_by_class(df: pd.DataFrame, metric: str, ylabel: str, out_name: str, log10: bool = False) -> None:
    PLOTS.mkdir(parents=True, exist_ok=True)
    ordered = df["best_shared_te_class"].value_counts().index.tolist()
    samples = []
    rng = np.random.default_rng(12)
    for label in ordered:
        vals = pd.to_numeric(df.loc[df["best_shared_te_class"].eq(label), metric], errors="coerce").to_numpy(dtype=float)
        vals = vals[np.isfinite(vals)]
        if log10:
            vals = vals[vals > 0]
            vals = np.log10(vals)
        if vals.size > 100_000:
            vals = rng.choice(vals, size=100_000, replace=False)
        samples.append(vals)
    fig, ax = plt.subplots(figsize=(7.2, 3.4), dpi=300)
    bp = ax.boxplot(samples, tick_labels=ordered, patch_artist=True, showfliers=False)
    for i, patch in enumerate(bp["boxes"]):
        patch.set_facecolor(COLORS[i % len(COLORS)])
        patch.set_edgecolor("#647089")
        patch.set_alpha(0.88)
    for key in ["whiskers", "caps", "medians"]:
        for artist in bp[key]:
            artist.set_color(INK)
            artist.set_linewidth(0.9)
    ax.set_ylabel(ylabel)
    ax.set_title(out_name.replace("_", " "), loc="center")
    ax.tick_params(axis="x", rotation=0)
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(PLOTS / f"{out_name}.png")
    fig.savefig(PLOTS / f"{out_name}.pdf")
    plt.close(fig)


def write_readme(df: pd.DataFrame, by_class: pd.DataFrame, by_family: pd.DataFrame, by_subfamily: pd.DataFrame) -> None:
    total = len(df)
    lines = [
        "# Same-Subfamily TE-Dominated IR Breakdown",
        "",
        "This folder zooms into IR calls whose 50% primary class is `Same-subfamily TE-dominated`.",
        "The dominant label is taken from `best_shared_te_family` and `best_shared_te_subfamily`, which require the same TE subfamily to cover at least 50% of both arms after the higher-priority satellite and inverted-segdup classes are removed.",
        "",
        f"Total same-subfamily TE-dominated calls: {total:,}.",
        "",
        "## Dominant RepeatMasker Class",
        "",
        "| class | calls | fraction | median arm bp | median spacer bp | median identity % |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in by_class.itertuples(index=False):
        lines.append(
            f"| {row.best_shared_te_class} | {row.ir_calls:,} | {row.fraction_of_same_subfamily_te:.3%} | "
            f"{row.median_mean_arm_len:,.0f} | {row.median_spacer_len:,.0f} | {row.median_identity:.3f} |"
        )
    lines.extend(
        [
            "",
            "## Top Dominant Families",
            "",
            "| family | calls | fraction | median arm bp | median spacer bp | median identity % |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for row in by_family.head(20).itertuples(index=False):
        lines.append(
            f"| {row.best_shared_te_family} | {row.ir_calls:,} | {row.fraction_of_same_subfamily_te:.3%} | "
            f"{row.median_mean_arm_len:,.0f} | {row.median_spacer_len:,.0f} | {row.median_identity:.3f} |"
        )
    lines.extend(
        [
            "",
            "## Top Dominant Subfamilies",
            "",
            "| subfamily | calls | fraction | median arm bp | median spacer bp | median identity % |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for row in by_subfamily.head(20).itertuples(index=False):
        lines.append(
            f"| {row.best_shared_te_subfamily} | {row.ir_calls:,} | {row.fraction_of_same_subfamily_te:.3%} | "
            f"{row.median_mean_arm_len:,.0f} | {row.median_spacer_len:,.0f} | {row.median_identity:.3f} |"
        )
    lines.extend(
        [
            "",
            "## Notes",
            "",
            "- `Simple_repeat`, `Unknown`, and other non-TE RepeatMasker classes are not eligible to define the `Same-subfamily TE-dominated` primary class in the current classification hierarchy.",
            "- Co-occurring non-TE annotations inside these calls are summarized separately in `cooccurring_repeat_class_composition.tsv`, `cooccurring_repeat_family_composition.tsv`, and `cooccurring_repeat_subfamily_composition.tsv`.",
            "- Median geometry tables include bootstrap confidence intervals for medians.",
        ]
    )
    (SUMMARY / "README.md").write_text("\n".join(lines) + "\n")


def main() -> int:
    global SUMMARY, PLOTS
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=BY_CHROM)
    parser.add_argument("--composition-dir", type=Path, default=BY_CHROM)
    parser.add_argument("--summary-pattern", default="*.ir_substrate_summary.tsv.gz")
    parser.add_argument("--composition-pattern", default="*.ir_substrate_composition_long.tsv.gz")
    parser.add_argument("--out-dir", type=Path, default=SUMMARY)
    args = parser.parse_args()

    SUMMARY = args.out_dir
    PLOTS = SUMMARY / "plots"
    SUMMARY.mkdir(parents=True, exist_ok=True)
    apply_theme()

    df = read_te_calls(args.input_dir, args.summary_pattern)
    df.to_csv(SUMMARY / "same_subfamily_te_dominated_calls.compact.tsv.gz", sep="\t", index=False)
    by_class = summarize_groups(df, "best_shared_te_class", "dominant_repeat_class_summary.tsv")
    by_family = summarize_groups(df, "best_shared_te_family", "dominant_repeat_family_summary.tsv")
    by_subfamily = summarize_groups(df, "best_shared_te_subfamily", "dominant_repeat_subfamily_summary.tsv")

    chrom_family = (
        df.groupby(["chrom", "best_shared_te_family"]).size().rename("ir_calls").reset_index()
    )
    chrom_family.to_csv(SUMMARY / "dominant_repeat_family_by_chromosome.tsv", sep="\t", index=False)
    genic_family = (
        df.groupby(["genic_intergenic_status", "best_shared_te_family"]).size().rename("ir_calls").reset_index()
    )
    genic_family.to_csv(SUMMARY / "dominant_repeat_family_by_genic_status.tsv", sep="\t", index=False)

    ids = set(df["ir_id"].astype(str))
    summarize_composition(args.input_dir, args.composition_dir, args.composition_pattern, ids)

    plot_top_counts(by_class, "best_shared_te_class", "Same-Subfamily TE IRs by Repeat Class", "dominant_repeat_class_counts")
    plot_top_counts(by_family, "best_shared_te_family", "Same-Subfamily TE IRs by Repeat Family", "dominant_repeat_family_counts")
    plot_top_counts(by_subfamily, "best_shared_te_subfamily", "Same-Subfamily TE IRs by Repeat Subfamily", "dominant_repeat_subfamily_counts")
    plot_metric_by_class(df, "mean_arm_len", "log10 mean arm length (bp)", "mean_arm_length_by_repeat_class_log10", True)
    plot_metric_by_class(df, "spacer_len", "log10 spacer length (bp)", "spacer_length_by_repeat_class_log10", True)
    plot_metric_by_class(df, "identity", "identity (%)", "identity_by_repeat_class", False)
    write_readme(df, by_class, by_family, by_subfamily)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
