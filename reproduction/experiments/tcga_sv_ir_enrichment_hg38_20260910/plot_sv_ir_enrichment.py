#!/usr/bin/env python3
"""Render the four focused SV-IR result figures as PDF and PNG."""

from __future__ import annotations

import argparse
import csv
import math
import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "tcga_sv_ir_matplotlib"))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, LogLocator, MaxNLocator


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
COLORS = {"observed": "#2878B5", "null": "#B8B8B8", "circular": "#2878B5", "pairing": "#D55E00"}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def number(row: dict[str, str], key: str) -> float:
    try:
        return float(row[key])
    except (KeyError, TypeError, ValueError):
        return math.nan


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.labelsize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "legend.frameon": False,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })


def save(fig, out_dir: Path, stem: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def percent_axis(axis) -> None:
    axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _pos: f"{100 * value:g}%"))
    axis.yaxis.set_major_locator(MaxNLocator(nbins=6))


def genome_row(rows, metric: str, null_model: str = "circular_shift_null"):
    return next(
        row for row in rows
        if row["scope"] == "genome" and row["orientation_stratum"] == "all"
        and row["metric"] == metric and row["null_model"] == null_model
    )


def plot_any_single_paired(results: Path, out_dir: Path) -> None:
    any_rows = read_tsv(results / "any_arm_breakpoint_enrichment.tsv")
    single_rows = read_tsv(results / "single_arm_breakpoint_enrichment.tsv")
    paired_rows = read_tsv(results / "paired_arm_breakpoint_enrichment.tsv")
    rows = [
        ("Any arm", genome_row(any_rows, "any_arm_breakpoint")),
        ("Exactly one arm", genome_row(single_rows, "exactly_one_breakpoint_in_arm")),
        ("Same IR, both arms", genome_row(paired_rows, "same_ir_paired_arm_breakpoint")),
    ]
    fig, axis = plt.subplots(figsize=(7.6, 4.8))
    x = list(range(len(rows)))
    width = 0.34
    observed = [number(row, "observed_tumor_weighted_value") for _, row in rows]
    null = [number(row, "null_mean") for _, row in rows]
    axis.bar([value - width / 2 for value in x], observed, width, color=COLORS["observed"], label="Observed")
    axis.bar([value + width / 2 for value in x], null, width, color=COLORS["null"], label="Circular-shift null mean")
    for index, value in enumerate(observed):
        axis.text(index - width / 2, value, f"{100 * value:.3g}%", ha="center", va="bottom", fontsize=8)
    for index, value in enumerate(null):
        axis.text(index + width / 2, value, f"{100 * value:.3g}%", ha="center", va="bottom", fontsize=8)
    axis.set_xticks(x, [label for label, _ in rows])
    axis.set_ylabel("Tumor-weighted SV event rate")
    axis.set_title("SV breakpoints in inverted-repeat arms")
    percent_axis(axis)
    axis.legend()
    axis.set_ylim(bottom=0)
    fig.tight_layout()
    save(fig, out_dir, "any_single_paired_arm_enrichment")


def plot_paired_by_scope(results: Path, out_dir: Path) -> None:
    rows = read_tsv(results / "paired_arm_breakpoint_enrichment.tsv")
    scopes = ["genome"] + CHROMS
    fig, axis = plt.subplots(figsize=(10.5, 5.1))
    model_defs = [
        definition for definition in (
            ("circular_shift_null", "Circular-shift null", COLORS["circular"]),
            ("ir_pairing_null", "IR-pairing null", COLORS["pairing"]),
        )
        if any(row["null_model"] == definition[0] for row in rows)
    ]
    offsets = [0.0] if len(model_defs) == 1 else [-0.12, 0.12]
    for (null_model, label, color), offset in zip(model_defs, offsets):
        selected = {
            row["scope"]: row for row in rows
            if row["null_model"] == null_model and row["orientation_stratum"] == "all"
        }
        values = [number(selected[scope], "observed_null_enrichment") if scope in selected else math.nan for scope in scopes]
        axis.scatter([index + offset for index in range(len(scopes))], values, s=26, color=color, label=label, zorder=3)
    axis.axhline(1, color="#555555", linewidth=1, linestyle="--")
    axis.set_xticks(range(len(scopes)), ["Genome"] + CHROMS, rotation=55, ha="right")
    axis.set_ylabel("Observed / null mean enrichment")
    axis.set_title("Same-IR paired-arm breakpoint enrichment")
    axis.yaxis.set_major_locator(MaxNLocator(nbins=7))
    axis.legend(ncol=2)
    axis.set_xlim(-0.7, len(scopes) - 0.3)
    fig.tight_layout()
    save(fig, out_dir, "paired_arm_observed_vs_null")


def plot_homology(results: Path, out_dir: Path) -> None:
    rows = read_tsv(results / "homologous_offset_enrichment.tsv")
    metrics = [
        ("median_d_homology", "Median normalized offset", False),
        ("fraction_d_le_005", "Fraction with d <= 0.05", True),
        ("fraction_d_le_010", "Fraction with d <= 0.10", True),
        ("fraction_d_le_020", "Fraction with d <= 0.20", True),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.0))
    for axis, (metric, title, as_percent) in zip(axes.flat, metrics):
        selected = [
            row for row in rows
            if row["scope"] == "genome" and row["orientation_stratum"] == "all" and row["metric"] == metric
        ]
        observed = number(selected[0], "observed_tumor_weighted_value")
        model_defs = [
            definition for definition in (
                ("circular_shift_null", "Circular shift", "Circular", COLORS["circular"]),
                ("ir_pairing_null", "IR pairing", "Pairing", COLORS["pairing"]),
            )
            if any(item["null_model"] == definition[0] for item in selected)
        ]
        for index, (null_model, label, _tick, color) in enumerate(model_defs):
            row = next(item for item in selected if item["null_model"] == null_model)
            mean = number(row, "null_mean")
            low = number(row, "null_p2_5")
            high = number(row, "null_p97_5")
            axis.errorbar(index, mean, yerr=[[mean - low], [high - mean]], fmt="o", color=color, capsize=5, label=label)
        axis.axhline(observed, color="#222222", linewidth=1.5, label="Observed")
        axis.text(0.98, 0.95, f"Observed: {observed:.4g}", transform=axis.transAxes, ha="right", va="top", fontsize=9)
        axis.set_xticks(range(len(model_defs)), [definition[2] for definition in model_defs])
        axis.set_xlim(-0.5, max(0.5, len(model_defs) - 0.5))
        axis.set_title(title)
        axis.set_ylabel("Tumor-weighted value")
        if as_percent:
            percent_axis(axis)
        else:
            axis.yaxis.set_major_locator(MaxNLocator(nbins=6))
    handles, labels = axes.flat[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.01))
    fig.suptitle("Homologous breakpoint positions: observed versus null", y=1.05, fontsize=14)
    fig.tight_layout()
    save(fig, out_dir, "homologous_offset_observed_vs_null")


def plot_orientation(results: Path, out_dir: Path) -> None:
    rows = read_tsv(results / "orientation_stratified_enrichment.tsv")
    orientations = ["++", "+-", "-+", "--", "interchromosomal", "unknown"]
    series = [
        ("Any arm", "any_arm_categories", "any_arm_breakpoint", "circular_shift_null", "#2878B5", "o"),
        ("Exactly one arm", "single_arm", "exactly_one_breakpoint_in_arm", "circular_shift_null", "#E69F00", "s"),
        ("Same IR, both arms", "paired_arm", "same_ir_paired_arm_breakpoint", "circular_shift_null", "#009E73", "^")
    ]
    fig, axis = plt.subplots(figsize=(8.8, 5.1))
    offset_width = 0.18
    plotted_values = []
    for series_index, (label, analysis, metric, null_model, color, marker) in enumerate(series):
        lookup = {
            row["orientation_stratum"]: number(row, "observed_null_enrichment")
            for row in rows
            if row["analysis"] == analysis and row["metric"] == metric and row["null_model"] == null_model
        }
        positions = [index + (series_index - 1) * offset_width for index in range(len(orientations))]
        values = [lookup.get(orientation, math.nan) for orientation in orientations]
        plotted_values.extend(value for value in values if math.isfinite(value) and value > 0)
        axis.scatter(positions, values, s=58, color=color, marker=marker, label=label, zorder=3)
    axis.axhline(1, color="#555555", linewidth=1, linestyle="--")
    axis.set_xticks(range(len(orientations)), orientations)
    axis.set_xlabel("Raw BEDPE orientation stratum")
    axis.set_ylabel("Observed / circular-null mean enrichment (log scale)")
    axis.set_title("Breakpoint enrichment by raw BND orientation")
    axis.set_yscale("log")
    axis.set_ylim(min(plotted_values) * 0.7, max(plotted_values) * 1.6)
    axis.yaxis.set_major_locator(LogLocator(base=10))
    axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _pos: f"{value:g}x"))
    axis.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.14))
    fig.tight_layout()
    save(fig, out_dir, "orientation_stratified_enrichment")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    setup_style()
    plot_any_single_paired(args.results_dir, args.out_dir)
    plot_paired_by_scope(args.results_dir, args.out_dir)
    plot_homology(args.results_dir, args.out_dir)
    plot_orientation(args.results_dir, args.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
