#!/usr/bin/env python3
"""Plot chromosome- and genome-level IR summaries across seven primates."""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import (  # noqa: E402
    BLUE,
    GRAY,
    GREEN,
    NEAR_BLACK,
    ORANGE,
    PURPLE,
    RED,
    annotate_bars,
    panel_label,
    plt,
    read,
    require_finite,
    save,
)


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "plots"
SPECIES_ORDER = [
    "human",
    "chimpanzee",
    "bonobo",
    "gorilla",
    "sumatran_orangutan",
    "bornean_orangutan",
    "siamang",
]
SPECIES_LABELS = {
    "human": "Human",
    "chimpanzee": "Chimpanzee",
    "bonobo": "Bonobo",
    "gorilla": "Gorilla",
    "sumatran_orangutan": "Sumatran orangutan",
    "bornean_orangutan": "Bornean orangutan",
    "siamang": "Siamang",
}
COLORS = [RED, BLUE, GREEN, ORANGE, PURPLE, "#3A9691", GRAY]
SIMILARITY_CMAP = LinearSegmentedColormap.from_list(
    "ir_similarity", ["#F4F5F7", BLUE, ORANGE, RED]
)


def short_chromosome(value: str) -> str:
    match = re.match(r"^chr([^_]+)", value)
    return match.group(1) if match else value


def species_assembly_label(species: str, assembly: str) -> str:
    return f"{SPECIES_LABELS[species]} | {assembly}"


def chromosome_plot(chromosome, genome) -> None:
    fig, axes = plt.subplots(len(SPECIES_ORDER), 1, figsize=(14.0, 17.0), sharey=True)
    global_max = max(chromosome.arm_coverage_percent.max(), genome.arm_coverage_percent.max())
    for index, (ax, species, color) in enumerate(zip(axes, SPECIES_ORDER, COLORS)):
        part = chromosome[chromosome.species.eq(species)].copy()
        total = genome[genome.species.eq(species)].iloc[0]
        values = np.r_[part.arm_coverage_percent.to_numpy(), total.arm_coverage_percent]
        labels = [short_chromosome(chrom) for chrom in part.chromosome] + ["Genome"]
        x = np.arange(len(values))
        bars = ax.bar(x[:-1], values[:-1], color=color, alpha=0.75, width=0.78)
        total_bar = ax.bar(x[-1], values[-1], color=color, alpha=1.0, width=0.78)
        ax.axvline(len(values) - 1.5, color=NEAR_BLACK, linewidth=0.7)
        ax.set_ylim(0, global_max * 1.18)
        ax.set_xticks(x, labels, rotation=0)
        ax.set_ylabel("IR-arm\ncoverage (%)")
        ax.set_title(
            species_assembly_label(species, total.assembly),
            loc="left",
            fontsize=10,
            fontweight="bold",
        )
        for bar in bars:
            ax.annotate(
                f"{bar.get_height():.1f}",
                (bar.get_x() + bar.get_width() / 2, bar.get_height()),
                xytext=(0, 2),
                textcoords="offset points",
                ha="center",
                va="bottom",
                rotation=90,
                fontsize=4.5,
                color=NEAR_BLACK,
            )
        annotate_bars(ax, total_bar, ".2f")
        if index == 0:
            panel_label(ax, "a", x=-0.07, y=1.1)
    axes[-1].set_xlabel("Primary-assembly chromosome (final bar: whole nuclear genome)")
    fig.suptitle(
        "Merged inverted-repeat arm coverage across primate T2T assemblies",
        fontsize=15,
        fontweight="bold",
        y=0.998,
    )
    save(fig, OUT, "primate_chromosome_arm_coverage", layout_rect=(0, 0, 1, 0.992))


def genome_plot(genome) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.4))
    x = np.arange(len(genome))
    labels = [
        f"{SPECIES_LABELS[row.species]}\n{row.assembly}"
        for row in genome.itertuples(index=False)
    ]
    panels = [
        ("arm_coverage_percent", "Nuclear genome covered\nby IR arms (%)", 1.0, ".2f"),
        ("median_arm_bp", "Median retained arm length (kb)", 1e-3, ".2f"),
        ("N_IRs", "Retained IRs (millions)", 1e-6, ".2f"),
    ]
    for index, (ax, (column, ylabel, scale, fmt)) in enumerate(zip(axes, panels)):
        values = genome[column].to_numpy() * scale
        bars = ax.bar(x, values, color=COLORS, alpha=0.9, width=0.72)
        ax.set_ylabel(ylabel)
        ax.set_xticks(x, labels, rotation=34, ha="right")
        ax.set_ylim(0, values.max() * 1.18)
        annotate_bars(ax, bars, fmt)
        panel_label(ax, chr(ord("a") + index))
    fig.suptitle(
        "Very-long inverted repeats across primate T2T primary assemblies",
        fontsize=15,
        fontweight="bold",
        y=0.99,
    )
    save(fig, OUT, "primate_genome_ir_summary", layout_rect=(0, 0, 1, 0.95))


def similarity_heatmap(similarity) -> None:
    require_finite(
        similarity,
        [
            "reciprocal_coverage_min",
            "best_alignment_identity",
            "coverage_weighted_identity",
        ],
        "Longest-IR pairwise similarity",
    )
    expected_pairs = len(SPECIES_ORDER) * (len(SPECIES_ORDER) - 1) // 2
    if len(similarity) != expected_pairs:
        raise ValueError(
            f"Longest-IR similarity: expected {expected_pairs} pairs, "
            f"found {len(similarity)}"
        )

    matrix = np.eye(len(SPECIES_ORDER), dtype=float) * 100.0
    species_index = {species: index for index, species in enumerate(SPECIES_ORDER)}
    observed_pairs = set()
    for row in similarity.itertuples(index=False):
        if row.species_a not in species_index or row.species_b not in species_index:
            raise ValueError(f"Unexpected species pair: {row.species_a}, {row.species_b}")
        pair = tuple(sorted((row.species_a, row.species_b)))
        if pair in observed_pairs:
            raise ValueError(f"Duplicate species pair: {pair}")
        observed_pairs.add(pair)
        i = species_index[row.species_a]
        j = species_index[row.species_b]
        value = float(row.coverage_weighted_identity) * 100.0
        matrix[i, j] = value
        matrix[j, i] = value

    labels = [SPECIES_LABELS[species] for species in SPECIES_ORDER]
    fig, ax = plt.subplots(figsize=(8.5, 8.0))
    image = ax.imshow(matrix, cmap=SIMILARITY_CMAP, vmin=0, vmax=100, aspect="equal")
    ax.set_xticks(np.arange(len(labels)), labels, rotation=42, ha="right")
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.set_xticks(np.arange(-0.5, len(labels), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(labels), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.6)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.tick_params(which="major", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    for i in range(len(labels)):
        for j in range(len(labels)):
            value = matrix[i, j]
            if i == j:
                label = "100"
            elif value >= 1:
                label = f"{value:.1f}"
            elif value > 0:
                label = f"{value:.2f}"
            else:
                label = "0"
            ax.text(
                j,
                i,
                label,
                ha="center",
                va="center",
                fontsize=10,
                fontweight="bold" if i == j else "normal",
                color="white" if value >= 45 else NEAR_BLACK,
            )

    colorbar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04)
    colorbar.set_label("Coverage-weighted identity (%)")
    ax.set_title(
        "Pairwise similarity of the longest retained IR in each primate",
        fontsize=14,
        fontweight="bold",
        pad=16,
    )
    fig.text(
        0.5,
        0.012,
        "Best of four arm pairings; score = alignment identity x smaller aligned-arm fraction",
        ha="center",
        va="bottom",
        fontsize=9,
        color=GRAY,
    )
    save(fig, OUT, "primate_longest_ir_similarity", layout_rect=(0, 0.04, 1, 1))


def main() -> None:
    chromosome = read(DATA / "chromosome_arm_coverage.tsv")
    genome = read(DATA / "genome_summary.tsv")
    similarity = read(DATA / "longest_ir_pairwise_similarity.tsv")
    require_finite(
        chromosome,
        ["chromosome_length_bp", "N_IRs", "arm_union_bp", "arm_coverage_percent"],
        "Primate chromosome summary",
    )
    require_finite(
        genome,
        ["genome_bp", "N_IRs", "arm_union_bp", "arm_coverage_percent", "median_arm_bp"],
        "Primate genome summary",
    )
    chromosome_plot(chromosome, genome)
    genome_plot(genome)
    similarity_heatmap(similarity)


if __name__ == "__main__":
    main()
