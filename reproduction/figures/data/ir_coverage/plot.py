#!/usr/bin/env python3
"""Plot chromosome and genome-wide IR-arm union coverage comparisons."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, CHROMS, GRAY, ORANGE, RED, annotate_bars, read, require_finite, save, plt

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"
CHROM_ALPHA = 0.75
GENOME_ALPHA = 0.95
HG38_COLOR = BLUE
T2T_COLOR = RED
BINNED_COVERAGE_COLOR = "#5572AA"
CENTROMERE_COLOR = "#C2494D"


def chromosome_labels_with_genome() -> list[str]:
    return [c.replace("chr", "") for c in CHROMS] + ["Genome"]


def bar_chromosomes_and_genome(ax, x, values, color, width=0.8, label=None):
    """Plot translucent chromosome bars followed by an opaque genome-total bar."""
    chrom_bars = ax.bar(x[:-1], values[:-1], width, color=color, alpha=CHROM_ALPHA, label=label)
    genome_bar = ax.bar(x[-1], values[-1], width, color=color, alpha=GENOME_ALPHA)
    ax.axvline(len(CHROMS) - 0.5, color=GRAY, linewidth=0.8)
    return chrom_bars, genome_bar


def annotate_genome_bar(ax, bar, fmt: str = ".2f", y_offset: float = 3) -> None:
    value = bar.get_height()
    ax.annotate(
        format(value, fmt),
        (bar.get_x() + bar.get_width() / 2, value),
        xytext=(0, y_offset),
        textcoords="offset points",
        ha="center",
        va="bottom",
        fontsize=6,
    )


def main() -> None:
    totals = read(DATA / "hg38_t2t_total.tsv")

    # Side-by-side assembly comparison uses arm unions and excludes spacers.
    # Chromosome-level bars are translucent; the final genome-wide totals are
    # opaque to distinguish the aggregate measurement.
    comp = read(DATA / "hg38_t2t_by_chrom.tsv")
    fig, ax = plt.subplots(figsize=(11.5, 4.7))
    labels = chromosome_labels_with_genome()
    x = np.arange(len(labels)); width = 0.39
    for offset, (assembly, color) in zip(
        [-width/2, width/2],
        [("hg38", HG38_COLOR), ("T2T-CHM13v2", T2T_COLOR)],
    ):
        part = comp[comp.assembly.eq(assembly)].set_index("chrom").reindex(CHROMS)
        total = totals[totals.assembly.eq(assembly)].total_ir_arm_union_pct.iloc[0]
        values = np.r_[part.ir_arm_union_pct_chr.to_numpy(), total]
        ax.bar(x[:-1] + offset, values[:-1], width, label=assembly, color=color, alpha=CHROM_ALPHA)
        genome_bar = ax.bar(x[-1] + offset, values[-1], width, color=color, alpha=GENOME_ALPHA)
        annotate_genome_bar(ax, genome_bar[0], ".2f")
    ax.axvline(len(CHROMS)-0.5, color=GRAY, linewidth=0.8)
    ax.set(ylabel="Genome/chromosome covered by IR arms (%)", xticks=x, xticklabels=labels)
    ax.legend()
    save(fig, OUT, "hg38_vs_t2t_by_chrom")

    # Sensitivity analysis excludes IRs with spacer length below 1 kb.
    spacer = read(DATA / "t2t_spacer_ge1kb_by_chrom.tsv").set_index("chrom").reindex(CHROMS).reset_index()
    spacer_total = read(DATA / "t2t_spacer_ge1kb_total.tsv").total_arm_union_pct_genome.iloc[0]
    spacer_values = np.r_[spacer.arm_union_pct_chrom.to_numpy(), spacer_total]
    fig, ax = plt.subplots(figsize=(11.0, 4.4))
    x = np.arange(len(spacer_values))
    chrom_bars, genome_bar = bar_chromosomes_and_genome(ax, x, spacer_values, T2T_COLOR)
    ax.set(ylabel="Chromosome covered by IR arms (%)", xticks=x,
           xticklabels=chromosome_labels_with_genome())
    annotate_bars(ax, chrom_bars, ".1f")
    annotate_bars(ax, genome_bar, ".2f")
    save(fig, OUT, "t2t_spacer_ge1kb")

    # Genomic position profile: each point is the fraction of a 1-Mb bin
    # covered by the merged IR-arm union. Vertical red lines mark the midpoint
    # of the active centromeric HOR array for each chromosome.
    binned = read(DATA / "t2t_binned_arm_coverage.tsv")
    centromeres = read(DATA / "t2t_centromeres.tsv").set_index("chrom")
    require_finite(binned, ["bin_start", "bin_end", "ir_arm_fraction"], "T2T binned IR-arm coverage")
    fig, ax = plt.subplots(figsize=(13.0, 4.8))
    cursor = 0.0
    tick_positions = []
    tick_labels = []
    for index, chrom_name in enumerate(CHROMS):
        part = binned[binned.chrom.eq(chrom_name)].sort_values("bin_start")
        require_finite(part, ["bin_start", "bin_end", "ir_arm_fraction"], f"{chrom_name} binned coverage")
        chrom_length = part.bin_end.max()
        x = cursor + (part.bin_start.to_numpy() + part.bin_end.to_numpy()) / 2
        if index % 2 == 0:
            ax.axvspan(cursor, cursor + chrom_length, color="#EEF2F7", alpha=0.8, linewidth=0, zorder=0)
        if chrom_name in centromeres.index:
            ax.axvline(cursor + centromeres.loc[chrom_name, "centromere_position_bp"],
                       color=CENTROMERE_COLOR, alpha=0.55, linewidth=0.7, zorder=1)
        ax.plot(x, part.ir_arm_fraction.to_numpy()*100, color=BINNED_COVERAGE_COLOR, linewidth=0.8, zorder=3)
        tick_positions.append(cursor + chrom_length)
        tick_labels.append(chrom_name.replace("chr", ""))
        cursor += chrom_length
    ax.plot([], [], color=CENTROMERE_COLOR, alpha=0.8, linewidth=1.0, label="Active centromere position")
    ax.set(xlabel="Chromosome", ylabel="1-Mb bin covered by IR arms (%)",
           xticks=tick_positions, xticklabels=tick_labels, ylim=(0, 104))
    ax.legend(loc="upper left")
    save(fig, OUT, "t2t_binned_arm_coverage_centromeres")

    plot_mirror_coverage()


def plot_mirror_coverage() -> None:
    # Mirror-repeat arm coverage is plotted alone because the IR and mirror
    # coverage scales differ by more than two orders of magnitude.
    mirror = read(DATA / "mirror_by_chrom.tsv").set_index("chrom").reindex(CHROMS)
    mirror_total = read(DATA / "mirror_total.tsv").total_arm_union_pct_genome.iloc[0]
    require_finite(mirror.reset_index(), ["arm_union_pct_chrom"], "T2T mirror coverage comparison")
    labels = chromosome_labels_with_genome()
    x = np.arange(len(labels), dtype=float)
    x[-1] += 0.75  # Separate the Genome label from chromosome Y.
    mirror_values = np.r_[mirror.arm_union_pct_chrom.to_numpy(), mirror_total]
    fig, ax = plt.subplots(figsize=(11.0, 4.3))
    _, mirror_genome_bar = bar_chromosomes_and_genome(ax, x, mirror_values, ORANGE)
    ax.set(ylabel="Mirror-arm coverage (%)", xticks=x, xticklabels=labels)
    annotate_bars(ax, mirror_genome_bar, ".4f")
    save(fig, OUT, "mirror_coverage")


if __name__ == "__main__":
    if "--mirror-only" in sys.argv:
        plot_mirror_coverage()
    else:
        main()
