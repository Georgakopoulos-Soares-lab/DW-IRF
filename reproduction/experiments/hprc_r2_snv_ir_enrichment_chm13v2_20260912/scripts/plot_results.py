#!/usr/bin/env python3
"""Create the compact PDF and PNG plot set for the HPRC2 SNV analysis."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter, MaxNLocator


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def save_both(fig: plt.Figure, output_dir: Path, stem: str) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(output_dir / f"{stem}.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def style_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#d8d8d8", linewidth=0.7, alpha=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=9)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--experiment-dir", required=True, type=Path)
    args = parser.parse_args()

    results = args.experiment_dir / "results"
    null = args.experiment_dir / "null"
    plots = args.experiment_dir / "plots"
    genome = read_tsv(results / "genomewide_snv_ir_enrichment.tsv")[0]
    chromosomes = read_tsv(results / "chromosome_snv_ir_enrichment.tsv")
    null_genome = read_tsv(null / "genomewide_null_summary.tsv")
    substitutions = read_tsv(results / "snv_substitution_class_enrichment.tsv")

    inside = float(genome["density_ir_individual_mean"]) * 1_000_000
    outside = float(genome["density_nonir_individual_mean"]) * 1_000_000
    enrichment = float(genome["enrichment_individual_mean"])
    fig, ax = plt.subplots(figsize=(6.4, 4.5))
    bars = ax.bar(["IR-arm callable bases", "Callable non-IR bases"], [inside, outside], color=["#176b87", "#8d99ae"])
    ax.set_ylabel("Individual-mean SNV density (SNVs per Mb)")
    ax.set_title("HPRC2 germline SNV density on CHM13v2 autosomes")
    ax.yaxis.set_major_locator(MaxNLocator(nbins=7))
    for bar, value in zip(bars, (inside, outside)):
        ax.text(bar.get_x() + bar.get_width() / 2, value, f"{value:,.1f}", ha="center", va="bottom", fontsize=9)
    ax.text(0.98, 0.94, f"Mean individual enrichment = {enrichment:.4f}x", transform=ax.transAxes, ha="right", va="top", fontsize=10)
    style_axis(ax)
    save_both(fig, plots, "genomewide_snv_enrichment")

    labels = [row["chrom"] for row in chromosomes]
    observed = np.log2([float(row["enrichment_individual_mean"]) for row in chromosomes])
    low = np.log2([float(row["null_ci_2.5"]) for row in chromosomes])
    high = np.log2([float(row["null_ci_97.5"]) for row in chromosomes])
    x = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(11.5, 5.2))
    ax.fill_between(x, low, high, color="#c8ccd0", alpha=0.75, label="95% circular-shift null interval")
    ax.plot(x, observed, "o-", color="#b23a48", linewidth=1.2, markersize=4.5, label="Observed")
    ax.axhline(0, color="#222222", linewidth=0.9)
    ax.set_xticks(x, labels, rotation=45, ha="right")
    ax.set_ylabel("log2 individual-mean SNV enrichment")
    ax.set_title("SNV enrichment in inverted-repeat arms by chromosome")
    ax.yaxis.set_major_locator(MaxNLocator(nbins=8))
    ax.legend(frameon=False, fontsize=9, loc="best")
    style_axis(ax)
    save_both(fig, plots, "chromosome_snv_enrichment")

    null_values = np.asarray([float(row["enrichment_individual_mean"]) for row in null_genome])
    observed_value = float(genome["enrichment_individual_mean"])
    fig, ax = plt.subplots(figsize=(7.2, 4.7))
    ax.hist(null_values, bins=35, color="#7a8794", edgecolor="white", linewidth=0.6)
    ax.axvline(observed_value, color="#b23a48", linewidth=2.2, label=f"Observed = {observed_value:.5f}")
    ax.axvline(np.mean(null_values), color="#176b87", linewidth=1.7, linestyle="--", label=f"Null mean = {np.mean(null_values):.5f}")
    ax.set_xlabel("Individual-mean SNV enrichment")
    ax.set_ylabel("Null iterations")
    ax.set_title("Observed genome-wide enrichment versus circular-shift null")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=8))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=7))
    ax.legend(frameon=False, fontsize=9)
    style_axis(ax)
    save_both(fig, plots, "observed_vs_null")

    class_labels = [row["substitution_class"] for row in substitutions]
    class_values = np.log2([float(row["enrichment_individual_mean"]) for row in substitutions])
    colors = ["#176b87" if value >= 0 else "#b23a48" for value in class_values]
    fig, ax = plt.subplots(figsize=(7.2, 4.7))
    bars = ax.bar(class_labels, class_values, color=colors)
    ax.axhline(0, color="#222222", linewidth=0.9)
    ax.set_xlabel("Canonical substitution class")
    ax.set_ylabel("log2 individual-mean SNV enrichment")
    ax.set_title("Observed SNV enrichment by substitution class")
    ax.yaxis.set_major_locator(MaxNLocator(nbins=8))
    for bar, value in zip(bars, class_values):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            value,
            f"{value:.3f}",
            ha="center",
            va="bottom" if value >= 0 else "top",
            fontsize=8,
        )
    style_axis(ax)
    save_both(fig, plots, "substitution_class_enrichment")


if __name__ == "__main__":
    main()
