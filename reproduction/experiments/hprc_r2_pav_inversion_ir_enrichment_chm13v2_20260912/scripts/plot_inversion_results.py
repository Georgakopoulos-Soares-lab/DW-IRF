#!/usr/bin/env python3
"""Render compact PNG/PDF figures for the PAV inversion/IR analysis."""

from __future__ import annotations

import argparse
import csv
import math
import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "hprc_pav_inv_matplotlib"))
Path(os.environ["MPLCONFIGDIR"]).mkdir(parents=True, exist_ok=True)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


SIZE_ORDER = ["50_999bp", "1kb_9999bp", "10kb_99999bp", "100kb_999999bp", "ge_1Mb"]
SIZE_LABELS = ["50 bp-1 kb", "1-10 kb", "10-100 kb", "100 kb-1 Mb", ">=1 Mb"]
COLORS = {"observed": "#176B87", "null": "#B7BEC8", "accent": "#C4522A", "ink": "#202428"}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def number(row: dict[str, str], key: str) -> float:
    try:
        return float(row[key])
    except (KeyError, ValueError):
        return math.nan


def save(fig: plt.Figure, output: Path, name: str) -> None:
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output / f"{name}.png", dpi=220, bbox_inches="tight", facecolor="white")
    fig.savefig(output / f"{name}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def style(axis: plt.Axes) -> None:
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#D9DDE2", linewidth=0.7, alpha=0.8)
    axis.set_axisbelow(True)
    axis.tick_params(colors=COLORS["ink"], labelsize=9)


def interval_errors(center: np.ndarray, low: np.ndarray, high: np.ndarray) -> np.ndarray:
    lower = np.maximum(0, np.nan_to_num(center - low, nan=0.0))
    upper = np.maximum(0, np.nan_to_num(high - center, nan=0.0))
    return np.vstack((lower, upper))


def labels_with_counts(summary_rows: list[dict[str, str]], include_same_ir: bool = False) -> list[str]:
    by_bin = {row["size_bin"]: row for row in summary_rows}
    labels = []
    for display, size_bin in zip(SIZE_LABELS, SIZE_ORDER):
        row = by_bin[size_bin]
        count = int(row["N_inversions"])
        if include_same_ir:
            same_ir = int(row["N_same_IR_observed"])
            labels.append(f"{display}\nN={count:,}; same-IR n={same_ir:,}")
        else:
            labels.append(f"{display}\nN={count:,}")
    return labels


def size_rate_plot(
    rows: list[dict[str, str]], summary_rows: list[dict[str, str]], metric: str,
    title: str, output: Path, name: str,
) -> None:
    selected = {row["size_bin"]: row for row in rows if row["metric"] == metric}
    obs = np.array([100 * number(selected[label], "observed_value") for label in SIZE_ORDER])
    null = np.array([100 * number(selected[label], "null_mean") for label in SIZE_ORDER])
    low = np.array([100 * number(selected[label], "null_ci_2.5") for label in SIZE_ORDER])
    high = np.array([100 * number(selected[label], "null_ci_97.5") for label in SIZE_ORDER])
    enrichment = np.array([number(selected[label], "observed_over_null_mean") for label in SIZE_ORDER])
    x, width = np.arange(len(SIZE_ORDER)), 0.36
    fig, axis = plt.subplots(figsize=(8.2, 4.8))
    bars = axis.bar(x - width / 2, obs, width, color=COLORS["observed"], label="Observed")
    axis.bar(
        x + width / 2, null, width, color=COLORS["null"], label="Null mean (95% null range)",
        yerr=interval_errors(null, low, high), capsize=3, error_kw={"elinewidth": 1, "ecolor": COLORS["ink"]},
    )
    for bar, value in zip(bars, enrichment):
        axis.text(bar.get_x() + bar.get_width() / 2, bar.get_height(), f"{value:.2f}x", ha="center", va="bottom", fontsize=8)
    if metric == "same_ir_paired_arm" and obs[0] == 0:
        axis.text(x[0] - width / 2, 1.2, "No observed\npairs", ha="center", va="bottom", fontsize=8, color=COLORS["ink"])
    axis.set_xticks(x, labels_with_counts(summary_rows))
    axis.set_ylabel("Inversions meeting criterion (%)")
    axis.set_title(title)
    axis.legend(frameon=False, ncol=2)
    axis.set_ylim(bottom=0)
    style(axis)
    save(fig, output, name)


def homology_plot(
    rows: list[dict[str, str]], summary_rows: list[dict[str, str]],
    support_rows: list[dict[str, str]], audit_rows: list[dict[str, str]], output: Path,
) -> None:
    selected = {(row["size_bin"], row["metric"]): row for row in rows}
    audit = {(row["size_bin"], row["metric"]): row for row in audit_rows}
    x, width = np.arange(len(SIZE_ORDER)), 0.36
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.6))
    for axis, metric, ylabel, multiplier in (
        (axes[0], "median_d", "Mean of individual median d", 1),
        (axes[1], "fraction_d_le_0.05", "Individual-weighted fraction with d <= 0.05 (%)", 100),
    ):
        obs = np.array([multiplier * number(selected[(label, metric)], "observed_value") for label in SIZE_ORDER])
        null = np.array([multiplier * number(audit[(label, metric)], "null_mean") for label in SIZE_ORDER])
        low = np.array([multiplier * number(audit[(label, metric)], "null_mean_MC_CI_2.5") for label in SIZE_ORDER])
        high = np.array([multiplier * number(audit[(label, metric)], "null_mean_MC_CI_97.5") for label in SIZE_ORDER])
        no_observed_pair = np.array(
            [int(next(row for row in summary_rows if row["size_bin"] == label)["N_same_IR_observed"]) == 0
             for label in SIZE_ORDER]
        )
        obs[no_observed_pair] = np.nan
        null[no_observed_pair] = np.nan
        low[no_observed_pair] = np.nan
        high[no_observed_pair] = np.nan
        observed_bars = axis.bar(x - width / 2, obs, width, color=COLORS["observed"], label="Observed")
        null_bars = axis.bar(
            x + width / 2, null, width, color=COLORS["null"], label="Null mean (95% MC CI)",
            yerr=interval_errors(null, low, high), capsize=3,
            error_kw={"elinewidth": 1, "ecolor": COLORS["ink"]},
        )
        value_format = (lambda value: f"{value:.3f}") if multiplier == 1 else (lambda value: f"{value:.1f}%")
        for bars, values in ((observed_bars, obs), (null_bars, null)):
            for bar, value in zip(bars, values):
                if math.isfinite(value):
                    axis.annotate(
                        value_format(value),
                        (bar.get_x() + bar.get_width() / 2, bar.get_height()),
                        xytext=(0, 4), textcoords="offset points",
                        ha="center", va="bottom", fontsize=7, color=COLORS["ink"],
                        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 0.4},
                    )
        axis.set_xticks(x, labels_with_counts(summary_rows))
        axis.set_ylabel(ylabel)
        axis.set_ylim(bottom=0)
        axis.set_ylim(top=axis.get_ylim()[1] * 1.08)
        for index in np.flatnonzero(no_observed_pair):
            axis.text(
                index, 0.035, "No observed\nsame-IR events",
                transform=axis.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=7, color=COLORS["ink"],
            )
        style(axis)
    axes[0].legend(frameon=False, ncol=2, loc="upper right")
    support = {row["size_bin"]: float(row["mean_same_IR_events_per_iteration"]) for row in support_rows}
    support_text = ", ".join(f"{support[label]:.3g}" for label in SIZE_ORDER)
    summary = {row["size_bin"]: row for row in summary_rows}
    observed_text = ", ".join(f"{int(summary[label]['N_same_IR_observed']):,}" for label in SIZE_ORDER)
    fig.suptitle("Homologous positions within paired inverted-repeat arms")
    fig.text(
        0.5, 0.04,
        "Observed same-IR inversions by bin: " + observed_text,
        ha="center", va="bottom", fontsize=8, color=COLORS["ink"],
    )
    fig.text(
        0.5, 0.012,
        "Mean null same-IR events/shift by bin: " + support_text + ". Predictive null ranges remain in the audit TSV.",
        ha="center", va="bottom", fontsize=8, color=COLORS["ink"],
    )
    fig.tight_layout(rect=(0, 0.1, 1, 0.95))
    save(fig, output, "homologous_offset_by_size")


def genome_overview(rows: list[dict[str, str]], output: Path) -> None:
    metrics = ["any_arm", "both_arm", "same_ir_paired_arm"]
    labels = ["Any arm", "Both in arms", "Same IR pair"]
    selected = {(row["size_bin"], row["metric"]): row for row in rows}
    x, width = np.arange(3), 0.36
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.5), sharey=True)
    for axis, group, heading in zip(axes, ["all_ge_50bp", "all_ge_1kb"], ["All inversions >=50 bp", "All inversions >=1 kb"]):
        obs = np.array([100 * number(selected[(group, metric)], "observed_value") for metric in metrics])
        null = np.array([100 * number(selected[(group, metric)], "null_mean") for metric in metrics])
        low = np.array([100 * number(selected[(group, metric)], "null_ci_2.5") for metric in metrics])
        high = np.array([100 * number(selected[(group, metric)], "null_ci_97.5") for metric in metrics])
        axis.bar(x - width / 2, obs, width, color=COLORS["observed"], label="Observed")
        axis.bar(
            x + width / 2, null, width, color=COLORS["null"],
            label="Null mean (95% null range)", yerr=interval_errors(null, low, high), capsize=3,
        )
        axis.set_xticks(x, labels)
        axis.set_title(heading)
        axis.set_ylim(bottom=0)
        style(axis)
    axes[0].set_ylabel("Inversions meeting criterion (%)")
    axes[0].legend(frameon=False)
    fig.suptitle("PAV germline inversion association with long inverted repeats")
    fig.tight_layout()
    save(fig, output, "genomewide_inversion_enrichment")


def chromosome_plot(rows: list[dict[str, str]], output: Path) -> None:
    selected = [row for row in rows if row["metric"] == "same_ir_paired_arm"]
    order = [f"chr{i}" for i in range(1, 23)]
    by_chrom = {row["scope"]: row for row in selected}
    values = np.array([number(by_chrom[chrom], "observed_over_null_mean") for chrom in order])
    plotted = np.where(values > 0, values, np.nan)
    fig, axis = plt.subplots(figsize=(10.8, 4.8))
    axis.bar(np.arange(len(order)), plotted, color=COLORS["accent"])
    axis.axhline(1, color=COLORS["ink"], linewidth=1, linestyle="--")
    axis.set_xticks(np.arange(len(order)), [chrom.removeprefix("chr") for chrom in order])
    axis.set_xlabel("Chromosome")
    axis.set_ylabel("Observed / circular-shift null mean")
    axis.set_title("Same-IR paired-arm enrichment by chromosome")
    axis.set_yscale("log")
    axis.set_ylim(1, max(10_000, np.nanmax(plotted) * 1.25))
    for index in np.flatnonzero(values == 0):
        row = by_chrom[order[index]]
        axis.scatter(index, 1.08, marker="v", s=28, facecolor="white", edgecolor=COLORS["ink"], zorder=3)
        axis.annotate(
            f"0x ({row['pooled_positive']}/{row['pooled_denominator']})",
            (index, 1.08), xytext=(0, 9), textcoords="offset points",
            ha="center", va="bottom", fontsize=7, color=COLORS["ink"],
        )
    style(axis)
    save(fig, output, "chromosome_same_ir_enrichment")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--experiment-dir", required=True, type=Path)
    args = parser.parse_args()
    results, plots = args.experiment_dir / "results", args.experiment_dir / "plots"
    size_rows = read_tsv(results / "inversion_size_stratified_enrichment.tsv")
    genome_rows = read_tsv(results / "inversion_genomewide_enrichment.tsv")
    homology_rows = read_tsv(results / "homologous_offset_enrichment.tsv")
    chromosome_rows = read_tsv(results / "chromosome_inversion_enrichment.tsv")
    size_summary_rows = read_tsv(results / "inversion_size_summary.tsv")
    support_rows = read_tsv(results / "homology_null_support_by_size.tsv")
    audit_rows = read_tsv(results / "homology_null_interval_audit.tsv")
    size_rate_plot(size_rows, size_summary_rows, "any_arm", "Any-arm inversion breakpoint rate by size", plots, "size_vs_any_arm_enrichment")
    size_rate_plot(size_rows, size_summary_rows, "both_arm", "Both-arm inversion breakpoint rate by size", plots, "size_vs_both_arm_enrichment")
    size_rate_plot(size_rows, size_summary_rows, "same_ir_paired_arm", "Same-IR paired-arm inversion rate by size", plots, "size_vs_same_IR_enrichment")
    homology_plot(homology_rows, size_summary_rows, support_rows, audit_rows, plots)
    genome_overview(genome_rows, plots)
    chromosome_plot(chromosome_rows, plots)


if __name__ == "__main__":
    main()
