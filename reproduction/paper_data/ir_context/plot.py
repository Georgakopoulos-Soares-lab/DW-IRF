#!/usr/bin/env python3
"""Plot IR genomic-context enrichment and substrate geometry."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import (
    BLUE, CHROMS, GRAY, NEAR_BLACK, ORANGE, PURPLE, RED,
    read, require_finite, save, plt,
)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"


def enrichment_plot(filename: str, stem: str, title: str) -> None:
    # Bars are observed log2 enrichment; horizontal intervals are the circular-shift 95% null range.
    df = read(DATA / filename).sort_values("log2_enrichment")
    fig, ax = plt.subplots(figsize=(7.0, max(3.2, 0.34 * len(df) + 1.2)))
    y = np.arange(len(df)); vals = df.log2_enrichment.to_numpy()
    ax.barh(y, vals, color=[BLUE if v >= 0 else RED for v in vals])
    if {"null_p025_log2_enrichment", "null_p975_log2_enrichment"}.issubset(df.columns):
        ax.hlines(y, df.null_p025_log2_enrichment, df.null_p975_log2_enrichment, color="black", linewidth=1.0)
    ax.axvline(0, color=GRAY, linewidth=0.8)
    ax.set(xlabel="log2 enrichment", yticks=y, yticklabels=df.label, title=title)
    if {"null_p025_log2_enrichment", "null_p975_log2_enrichment"}.issubset(df.columns):
        ax.legend(handles=[Line2D([],[],color='black',linewidth=1,label='95% circular-shift null interval')],fontsize=8)
    save(fig, OUT, stem)


def main() -> None:
    enrichment_plot("genomic_context.tsv", "genomic_context", "IR-arm genomic context")

    # Consolidated genome-wide context view, matching the question-oriented
    # presentation while deliberately excluding the separate TCGA analysis.
    consolidated = read(DATA / "consolidated_enrichment.tsv").sort_values("log2_enrichment")
    require_finite(
        consolidated,
        ["log2_enrichment", "null_p025_log2_enrichment", "null_p975_log2_enrichment"],
        "consolidated IR-arm enrichment",
    )
    color_by_annotation = {
        "exon": ORANGE,
        "gene_body": BLUE,
        "intron": PURPLE,
        "intergenic": "#8EAF6A",
        "repeat_any": "#2E7D6B",
    }
    legend_labels = {
        "exon": "Exon",
        "gene_body": "Genic region",
        "intron": "Intron",
        "intergenic": "Intergenic",
        "repeat_any": "Repeat regions",
    }
    if set(consolidated.annotation) != set(color_by_annotation):
        raise ValueError("consolidated IR-arm enrichment: unexpected annotation set")

    y = np.arange(len(consolidated))
    fig, ax = plt.subplots(figsize=(11.2, 5.6))
    colors = [color_by_annotation[annotation] for annotation in consolidated.annotation]
    ax.barh(y, consolidated.log2_enrichment, color=colors, height=0.72)
    ax.hlines(
        y,
        consolidated.null_p025_log2_enrichment,
        consolidated.null_p975_log2_enrichment,
        color=NEAR_BLACK,
        linewidth=1.0,
        zorder=4,
    )
    ax.axvline(0, color=GRAY, linewidth=0.9)
    ax.grid(axis="x", color="#E2E8F0", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set(
        xlabel="log2 enrichment",
        yticks=y,
        yticklabels=consolidated.question,
        ylim=(-0.7, len(consolidated) + 1.7),
    )
    ax.set_title("Consolidated IR-arm enrichment", fontsize=18, pad=12)
    ax.set_xlabel("log2 enrichment", fontsize=15)
    ax.tick_params(axis="x", labelsize=12)
    ax.tick_params(axis="y", labelsize=12, pad=8)
    annotation_order = ["exon", "gene_body", "intron", "intergenic", "repeat_any"]
    handles = [
        Patch(facecolor=color_by_annotation[annotation], label=legend_labels[annotation])
        for annotation in annotation_order
    ]
    handles.extend(
        [
            Line2D([0], [0], color=NEAR_BLACK, linewidth=1.0, label="95% circular-shift null"),
            Line2D([0], [0], color=GRAY, linewidth=0.9, label="No enrichment"),
        ]
    )
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.99),
        ncol=4,
        fontsize=10,
        handlelength=1.6,
        columnspacing=1.15,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=1.0,
    )
    save(fig, OUT, "consolidated_enrichment")

    # Chromosome-level genomic context retains the same 1,000 chromosome-wise
    # circular-shift null used by the source analysis. RepeatMasker classes are
    # intentionally excluded from this paper-facing bundle.
    by_chrom = read(DATA / "genomic_context_by_chrom.tsv")
    by_chrom = by_chrom[
        by_chrom.question_group.eq("consolidated")
        & by_chrom.annotation.isin(["gene_body", "exon", "intron", "intergenic"])
    ]
    contexts = [
        ("gene_body", "Gene body"), ("exon", "Exon"),
        ("intron", "Intron"), ("intergenic", "Intergenic"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.0), sharex=True)
    x = np.arange(len(CHROMS))
    for ax, (annotation, label) in zip(axes.flat, contexts):
        part = by_chrom[by_chrom.annotation.eq(annotation)].set_index("chrom").reindex(CHROMS).reset_index()
        require_finite(part, ["log2_enrichment", "null_p025_log2_enrichment", "null_p975_log2_enrichment"],
                       f"{label} chromosome enrichment")
        values = part.log2_enrichment.to_numpy()
        ax.bar(x, values, color=[BLUE if value >= 0 else RED for value in values])
        ax.vlines(x, part.null_p025_log2_enrichment, part.null_p975_log2_enrichment,
                  color="black", linewidth=0.65)
        ax.axhline(0, color=GRAY, linewidth=0.8)
        ax.set(title=label, ylabel="log2 enrichment", xticks=x,
               xticklabels=[chrom.replace("chr", "") for chrom in CHROMS])
    fig.text(.5,.005,'Bars: observed log2 enrichment. Black intervals: 95% circular-shift null range.',ha='center',fontsize=8)
    save(fig, OUT, "genomic_context_by_chrom", layout_rect=(0,.03,1,1))

    # Mutually exclusive substrate classes use a 50% paired-arm coverage threshold.
    counts = read(DATA / "substrate_counts.tsv").sort_values("fraction")
    fig, ax = plt.subplots(figsize=(7.2, 4.3))
    y = np.arange(len(counts))
    ax.barh(y, counts.fraction * 100, color=ORANGE)
    ax.set(xlabel="IR calls (%)", yticks=y, yticklabels=counts.primary_class)
    for yi, value in zip(y, counts.fraction * 100):
        ax.text(value, yi, f" {value:.2f}%", va="center", fontsize=7)
    save(fig, OUT, "substrate_classes")

    # Median geometry with bootstrap 95% intervals is plotted separately by metric.
    geom = read(DATA / "substrate_geometry.tsv")
    for metric, ylabel, stem, logy in [
        ("mean_arm_len", "Median arm length (bp)", "substrate_arm_length", True),
        ("spacer_len", "Median spacer length (bp)", "substrate_spacer", True),
        ("identity", "Median identity (%)", "substrate_identity", False),
    ]:
        part = geom[geom.metric.eq(metric)].sort_values("median", ascending=False)
        fig, ax = plt.subplots(figsize=(8.0, 4.4))
        x = np.arange(len(part)); y = part["median"].to_numpy()
        err = np.vstack([y-part.bootstrap_p025_median, part.bootstrap_p975_median-y])
        ax.bar(x, y, color=BLUE)
        ax.errorbar(x, y, yerr=err, fmt="none", color="black", capsize=2, linewidth=0.8)
        ax.set(ylabel=ylabel, xticks=x, xticklabels=part.primary_class, yscale="log" if logy else "linear")
        ax.tick_params(axis="x", rotation=35)
        save(fig, OUT, stem)


if __name__ == "__main__":
    main()
