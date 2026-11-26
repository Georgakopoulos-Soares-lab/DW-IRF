"""Render manuscript figures from completed TE-age, phyloP, and gene-age results."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator, PercentFormatter, StrMethodFormatter
import numpy as np
import pandas as pd

TE = Path(__file__).resolve().parents[1]
PHYLOP = TE.parent / "phylop_evolutionary_depth_20261115"
GENE = TE.parent / "gene_age_ir_enrichment_20261104"
INK = "#202e38"
MUTED = "#576671"
BLUE = "#286480"
LIGHT_BLUE = "#d7e7ee"
RUST = "#a14e36"
GRAY = "#687680"
GRID = "#e7edf0"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": "#bac5cc",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.spines.left": False,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.major.size": 0,
    "ytick.major.size": 0,
    "xtick.major.pad": 6,
    "ytick.major.pad": 6,
    "pdf.fonttype": 42,
})


def read(path):
    return pd.read_csv(path, sep="\t")


def save(fig, experiment, name, sources=None):
    directory = experiment / "plots"
    directory.mkdir(exist_ok=True)
    for extension in ("pdf", "png"):
        fig.savefig(directory / f"{name}.{extension}", dpi=300, facecolor="white")
    for panel, frame in (sources or {}).items():
        frame.to_csv(directory / f"{name}.{panel}.source.tsv", sep="\t", index=False)
    plt.close(fig)


def panel(ax, title):
    ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=11)


def grid(ax, axis):
    ax.set_axisbelow(True)
    ax.grid(axis=axis, color=GRID, linewidth=0.8)


def interval(ax, centers, values, lo, hi, axis):
    distances = np.vstack((values - lo, hi - values))
    errors = {"xerr" if axis == "x" else "yerr": np.maximum(0, distances)}
    x, y = (values, centers) if axis == "x" else (centers, values)
    ax.errorbar(x, y, fmt="none", color=INK, linewidth=1.15, capsize=2.6, zorder=3, **errors)


def te_figure():
    l1 = read(TE / "results/subfamily_arm_enrichment.tsv").query(
        "universe == 'all_primary' and context == 'all' and spacer_set == 'all_spacers' and family == 'L1'"
    )
    ages = read(TE / "subfamily_age_manifest.tsv").dropna(subset=["ordinal"])
    ci = read(TE / "results/subfamily_enrichment_chromosome_ci.tsv").query("universe == 'all_primary'")
    l1 = (l1.merge(ages[["family", "subfamily", "ordinal"]], on=["family", "subfamily"])
          .merge(ci[["family", "subfamily", "ci_low", "ci_high"]], on=["family", "subfamily"])
          .sort_values("ordinal"))
    assert len(l1) == 15
    adjustment = read(TE / "results/copy_age_adjustment.tsv").query("family == 'L1'")
    opportunities = read(TE / "results/opportunity_age_summary.tsv")
    alu = read(TE / "results/clade_enrichment.tsv").query(
        "universe == 'all_primary' and scope == 'all' and spacer_set == 'all_spacers' "
        "and group in ['AluJ', 'AluS', 'AluY']"
    )
    catalogue = read(TE / "results/sequence_pair_summary.tsv")
    catalogue["age_group"] = np.where(catalogue.subfamily.str.fullmatch("L1HS|L1PA[2-6]"), "Recent", "Older")
    catalogue = (catalogue.groupby("age_group")[["supported", "sampled"]].sum()
                 .reindex(["Recent", "Older"]).reset_index())

    fig = plt.figure(figsize=(11.5, 7.5))
    outer = fig.add_gridspec(2, 2, left=.08, right=.97, bottom=.09, top=.93, wspace=.36, hspace=.53,
                             width_ratios=[1.25, 1])
    ax = fig.add_subplot(outer[0, 0])
    panel(ax, "a   L1 subfamily enrichment in IR arms")
    x = np.arange(len(l1))
    ax.bar(x, l1.fold, color=BLUE, width=.72)
    interval(ax, x, l1.fold, l1.ci_low, l1.ci_high, "y")
    ax.axhline(1, color=GRAY, linestyle="--", linewidth=1)
    ax.set_xticks(x, l1.subfamily.str.removeprefix("L1"), rotation=45, ha="right")
    ax.set(xlim=(-.65, len(x) - .35), ylim=(0, 8), ylabel="Observed / expected",
           xlabel="L1 subfamily (youngest → oldest)")
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}×"))
    grid(ax, "y")

    ax = fig.add_subplot(outer[0, 1])
    panel(ax, "b   Recent vs older L1 copy overlap")
    y = np.arange(len(adjustment))
    values = adjustment.difference_mean_annotated_copy_fraction * 100
    ax.barh(y, values, height=.57, color=[BLUE, BLUE, BLUE, RUST])
    interval(ax, y, values, adjustment.ci_low * 100, adjustment.ci_high * 100, "x")
    for row, (value, high) in enumerate(zip(values, adjustment.ci_high * 100)):
        ax.text(high + .7, row, f"{value:+.1f}", va="center", fontsize=9)
    ax.set_yticks(y, ["Unadjusted", "Chromosome only", "+ Copy length", "+ Divergence\nand context"])
    ax.set(xlim=(0, 32), ylim=(3.55, -.55), xlabel="Difference in IR-arm overlap (percentage points)")
    ax.xaxis.set_major_locator(MultipleLocator(10))
    grid(ax, "x")

    header = fig.add_subplot(outer[1, 0], frame_on=False)
    header.set_axis_off()
    panel(header, "c   L1 pair sequence support")
    inner = outer[1, 0].subgridspec(2, 2, height_ratios=[.23, 1], width_ratios=[1, 1.35], wspace=.18)
    ir = fig.add_subplot(inner[1, 0])
    pairs = fig.add_subplot(inner[1, 1], sharey=ir)
    x = np.arange(len(catalogue))
    rates = catalogue.supported / catalogue.sampled * 100
    ir.bar(x, rates, width=.58, color=GRAY)
    for index, row in enumerate(catalogue.itertuples()):
        ir.text(index, rates.iloc[index] + 3, f"{row.supported}/{row.sampled}", ha="center", va="bottom", fontsize=8)
    ir.set_title("Sampled long-IR loci", fontsize=9, pad=5)
    for orientation, color, offset in (("direct", LIGHT_BLUE, -.18), ("inverted", BLUE, .18)):
        rows = opportunities[opportunities.orientation.eq(orientation)].set_index("age_group").loc[["HS/PA2–6", "PA7–16"]]
        support = rows.design_weighted_sequence_support * 100
        pairs.bar(x + offset, support, width=.30, color=color, edgecolor=BLUE, linewidth=.7)
        for index, value in enumerate(support):
            pairs.text(index + offset, value + 2, f"{value:.0f}%", ha="center", va="bottom", fontsize=8)
    pairs.set_title("Independent copy pairs (weighted)", fontsize=9, pad=5)
    pairs.legend(handles=[Patch(facecolor=LIGHT_BLUE, edgecolor=BLUE, label="Direct"),
                          Patch(facecolor=BLUE, label="Inverted")],
                 loc="upper center", bbox_to_anchor=(.5, 0), ncol=2, frameon=False,
                 fontsize=8, handlelength=1.2, borderaxespad=2.9, columnspacing=1.2)
    for ax in (ir, pairs):
        ax.set_xticks(x, ["Recent", "Older"])
        ax.set(xlim=(-.52, 1.52), ylim=(0, 105), yticks=[0, 50, 100])
        grid(ax, "y")
    ir.set_ylabel("Sequence test passed")
    ir.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    pairs.tick_params(labelleft=False)

    ax = fig.add_subplot(outer[1, 1])
    panel(ax, "d   Alu sequence within long IR arms")
    ax.bar(alu.group, alu.fold, color=BLUE, width=.58)
    ax.axhline(1, color=GRAY, linestyle="--", linewidth=1)
    for index, value in enumerate(alu.fold):
        ax.text(index, value + .027, f"{value:.2f}×", ha="center", va="bottom", fontsize=9)
    ax.set(ylim=(0, 1.1), ylabel="Observed / expected", yticks=[0, .25, .5, .75, 1])
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}×"))
    grid(ax, "y")

    fig.text(.634, .023, "Recent L1: L1HS and L1PA2–6   ·   Older L1: L1PA7–16",
             fontsize=8, color=MUTED)
    save(fig, TE, "te_age_and_ir_homology",
         {"a": l1, "b": adjustment, "c_opportunities": opportunities, "c_catalogue": catalogue, "d": alu})


def phylop_figure():
    paired = read(PHYLOP / "results/paired_results.tsv").query(
        "context == 'same_gene' and threshold == 0.5 and "
        "((mode == 'track_callable' and locus_set == 'own_eligible') or "
        "(mode == 'common_sites' and locus_set == 'common_eligible_loci'))"
    )
    genome = read(PHYLOP / "results/genome_results.tsv").query("region == 'arms'")
    tracks = ["primate17", "mammal241", "vertebrate100"]
    labels = ["17-way primates", "241-way mammals", "100-way vertebrates"]
    site_sets = [
        ("track_callable", BLUE, -.18, "Sites scored in each track"),
        ("common_sites", RUST, .18, "Only sites scored in all three tracks"),
    ]
    fig, axs = plt.subplots(1, 2, figsize=(10.2, 3.55), sharey=True, sharex=True)
    fig.subplots_adjust(left=.18, right=.98, top=.76, bottom=.22, wspace=.13)
    for ax, title, contrast in zip(
        axs, ["a   Within the same gene", "b   Genome-wide"], ["Arms − intervening spacers", "Arms − non-arm sequence"]
    ):
        ax.set_title(f"{title}\n{contrast}", loc="left", fontsize=11, linespacing=1.5, pad=12)
        ax.set(xlim=(-.127, .003), ylim=(2.54, -.54))
        ax.set_xticks([-.12, -.09, -.06, -.03, 0])
        ax.set_yticks(np.arange(len(tracks)), labels)
        grid(ax, "x")
        ax.axvline(0, color=INK, linewidth=.9, zorder=2)

    for mode, color, offset, _ in site_sets:
        gene = paired[paired["mode"].eq(mode)].set_index("track").loc[tracks]
        whole = genome[genome["mode"].eq(mode)].set_index("track").loc[tracks]
        y = np.arange(len(tracks)) + offset
        for ax, values in zip(axs, [gene.delta, whole.arm_minus_nonarm]):
            ax.barh(y, values, color=color, height=.29)
            for position, value in zip(y, values):
                ax.text(-.004, position, f"{value:.3f}".replace("-", "−"), color="white",
                        ha="right", va="center", fontsize=8, weight="bold")
        interval(axs[0], y, gene.delta, gene.ci_low, gene.ci_high, "x")

    fig.legend(handles=[Patch(facecolor=color, label=label) for _, color, _, label in site_sets],
               loc="upper center", bbox_to_anchor=(.58, .995), ncol=2, frameon=False)
    fig.text(.58, .078, "Difference in mean phyloP  ·  Negative values indicate lower scores in IR arms",
             ha="center", fontsize=10)
    fig.text(.58, .024, "Whiskers show 95% gene-block bootstrap intervals in panel a.", ha="center", fontsize=8, color=MUTED)
    save(fig, PHYLOP, "phylop_depth_contrasts", {"a": paired, "b": genome})


def gene_age_figure():
    data = read(GENE / "results/gene_age_ir_enrichment.tsv").query(
        "cohort == 'protein_coding'"
    ).sort_values("ordered_age_index")
    classes = ["Ancient / cellular", "Eukaryote", "Metazoan", "Vertebrate", "Mammal-specific", "Primate-specific"]
    fig, ax = plt.subplots(figsize=(8.6, 4.5))
    fig.subplots_adjust(left=.24, right=.96, top=.78, bottom=.19)
    y = np.arange(len(data))
    observed = data.observed_expected_ratio
    colors = np.where(observed > 1, RUST, BLUE)
    ax.barh(y - .09, observed, height=.39, color=colors)
    for i, (value, lo, hi) in enumerate(zip(observed, data.null_relative_q025, data.null_relative_q975)):
        ax.text(value + .035, i - .09, f"{value:.2f}×", va="center", fontsize=9)
        ax.hlines(i + .23, lo, hi, color=GRAY, linewidth=1.55, zorder=3)
        ax.vlines([lo, hi], i + .17, i + .29, color=GRAY, linewidth=1.18, zorder=3)
    ax.axvline(1, color=GRAY, linewidth=1, linestyle="--")
    ax.set_yticks(y, classes)
    ax.set(xlim=(0, 1.92), ylim=(5.54, -.54), xlabel="IR-arm base pairs observed / expected")
    ax.xaxis.set_major_locator(MultipleLocator(.25))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}×"))
    grid(ax, "x")
    fig.text(.24, .93, "IR-arm overlap by protein-coding gene age", fontsize=14, weight="bold")
    fig.legend(handles=[Patch(facecolor=BLUE, label="Observed below 1×"),
                        Patch(facecolor=RUST, label="Observed above 1×"),
                        Line2D([0], [0], color=GRAY, marker="|", label="Central 95% of shifted null")],
               loc="upper left", bbox_to_anchor=(.232, .896), ncol=3, frameon=False, fontsize=9)
    fig.text(.24, .047, "CHM13v2  ·  Gene age classes ordered oldest to youngest  ·  1,000 circular shifts",
             fontsize=8, color=MUTED)
    save(fig, GENE, "gene_age_ir_enrichment")


if __name__ == "__main__":
    te_figure()
    phylop_figure()
    gene_age_figure()
