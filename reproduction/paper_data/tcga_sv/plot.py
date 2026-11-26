#!/usr/bin/env python3
"""Plot tumor-weighted TCGA SV breakpoint, homology, and orientation enrichment."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, CHROMS, GRAY, ORANGE, RED, read, require_finite, save, plt, BREAKPOINT_CATEGORY_METRICS, BREAKPOINT_CATEGORY_TICKLABELS, BREAKPOINT_CATEGORY_NOTE, plot_breakpoint_category_enrichment
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"


def percent_label(value: float) -> str:
    """Format percentages precisely enough to retain small null rates."""
    return f"{value:.2f}%" if value >= 0.1 else f"{value:.3f}%"


def enrichment_label(value: float) -> str:
    """Format observed/null enrichment without hiding sub-unity values."""
    return f"{value:.1f}x" if value >= 10 else f"{value:.2f}x"


def genome_row(filename: str):
    df = read(DATA / filename)
    return df[(df.scope == "genome") & (df.orientation_stratum == "all")].iloc[0]


def main() -> None:
    # Main rates use equal tumor weight after averaging callsets within tumor.
    categories = read(DATA / 'breakpoint_categories.tsv').set_index('metric').loc[BREAKPOINT_CATEGORY_METRICS]
    require_finite(categories.reset_index(),['observed_value','null_mean','null_p2_5','null_p97_5'],'TCGA SV event categories')
    rows = [categories.loc[k] for k in BREAKPOINT_CATEGORY_METRICS]
    labels = BREAKPOINT_CATEGORY_TICKLABELS
    fig, ax = plt.subplots(figsize=(8.4, 5.3)); x = np.arange(3); width = 0.36
    observed = np.array([r.observed_value*100 for r in rows])
    expected = np.array([r.null_mean*100 for r in rows])
    lower = np.array([r.null_p2_5*100 for r in rows])
    upper = np.array([r.null_p97_5*100 for r in rows])
    observed_bars = ax.bar(x-width/2, observed, width, color=BLUE, label="Observed")
    expected_bars = ax.bar(x+width/2, expected, width, color=ORANGE,
                           label="Circular-shift null mean")
    ax.errorbar(x+width/2, expected, yerr=np.vstack([expected-lower, upper-expected]),
                fmt="none", color="black", capsize=2, linewidth=0.8)
    ax.set(
        ylabel="Tumor-weighted event rate (%)",
        xticks=x,
        xticklabels=labels,
        ylim=(0, 25.5),
        title="TCGA SV breakpoint association with inverted-repeat arms",
    )
    ax.tick_params(axis='x', labelsize=10)
    ax.legend(loc="upper right", fontsize=10)
    for bars_group, values in ((observed_bars, observed), (expected_bars, expected)):
        for bar, value in zip(bars_group, values):
            ax.annotate(
                percent_label(value),
                (bar.get_x() + bar.get_width()/2, bar.get_height()),
                xytext=(0, 4),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7,
            )
    for index, row in enumerate(rows):
        group_top = max(observed[index], upper[index])
        ax.text(
            index,
            group_top + 1.0,
            f'{enrichment_label(row.observed_to_expected_ratio)}\n[{row.ratio_ci95_low:.2f}, {row.ratio_ci95_high:.2f}]',
            ha="center",
            va="bottom",
            fontsize=8,
            fontweight="bold",
        )
    fig.text(.5,.07,BREAKPOINT_CATEGORY_NOTE,ha='center',fontsize=7)
    fig.text(.5,.04,'Brackets: 95% tumor-bootstrap CI for enrichment, conditional on the fixed circular-null mean.',ha='center',fontsize=7)
    fig.text(.5,.01,'Blue: observed point values. Orange: circular-null means; whiskers: central 95% range of 1,000 shifts.',ha='center',fontsize=7)
    save(fig, OUT, "any_single_paired",layout_rect=(0,.11,1,1))
    plot_breakpoint_category_enrichment(DATA,OUT,'TCGA SV breakpoint-category enrichment')

    # Same-IR paired enrichment is shown chromosome by chromosome on a log scale.
    paired = read(DATA / "paired_arm.tsv")
    paired = paired[(paired.orientation_stratum == "all") & paired.scope.isin(CHROMS)].set_index("scope").reindex(CHROMS)
    fig, ax = plt.subplots(figsize=(10.5, 4.4))
    ax.bar(np.arange(len(paired)), paired.observed_null_enrichment, color=BLUE)
    ax.axhline(1, color=GRAY, linewidth=0.8); ax.set_yscale("log")
    ax.set(ylabel="Observed / circular null", xticks=np.arange(len(paired)), xticklabels=[c.replace("chr", "") for c in CHROMS])
    save(fig, OUT, "paired_by_chrom")

    # Homology metrics test correspondence after reversing the right-arm coordinate.
    # Median d and threshold fractions have different meanings and scales, so they
    # are shown in separate panels. Metric names are validated explicitly because
    # a typo here previously produced a silently incomplete figure.
    hom = read(DATA / "homology.tsv")
    hom = hom[(hom.scope == "genome") & (hom.orientation_stratum == "all")]
    median = hom[hom.metric.eq("median_d_homology")]
    fractions = hom.set_index("metric").reindex(
        ["fraction_d_le_005", "fraction_d_le_010", "fraction_d_le_020"]
    ).reset_index()
    required = ["observed_tumor_weighted_value", "null_mean", "null_p2_5", "null_p97_5"]
    require_finite(median, required, "TCGA SV median homologous offset")
    require_finite(fractions, required, "TCGA SV homologous-offset fractions")
    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.1), gridspec_kw={"width_ratios": [0.75, 2.25]})
    width = 0.34
    med_obs = median.observed_tumor_weighted_value.iloc[0]
    med_null = median.null_mean.iloc[0]
    med_err = [[med_null-median.null_p2_5.iloc[0]], [median.null_p97_5.iloc[0]-med_null]]
    bars = axes[0].bar([-width/2, width/2], [med_obs, med_null], width,
                       color=[BLUE, ORANGE])
    axes[0].errorbar([width/2], [med_null], yerr=med_err, fmt="none",
                     color="black", capsize=3, linewidth=0.8)
    axes[0].set(ylabel="Normalized offset d", xticks=[-width/2, width/2],
                xticklabels=["Observed", "Null mean"], title="Median d")
    for bar in bars:
        axes[0].text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.006,
                     f"{bar.get_height():.3f}", ha="center", fontsize=7)
    x = np.arange(3)
    obs = fractions.observed_tumor_weighted_value.to_numpy()*100
    null = fractions.null_mean.to_numpy()*100
    lo = fractions.null_p2_5.to_numpy()*100
    hi = fractions.null_p97_5.to_numpy()*100
    obs_bars = axes[1].bar(x-width/2, obs, width, color=BLUE, label="Observed")
    null_bars = axes[1].bar(x+width/2, null, width, color=ORANGE, label="Null mean")
    axes[1].errorbar(x+width/2, null, yerr=np.vstack([null-lo, hi-null]),
                     fmt="none", color="black", capsize=2, linewidth=0.8)
    axes[1].set(ylabel="Same-IR paired events (%)", xticks=x,
                xticklabels=["d <= 0.05", "d <= 0.10", "d <= 0.20"],
                title="Homologous-position correspondence", ylim=(0, 108))
    # Use an explicit figure-level legend so both panels share one color key and
    # reserve space for it; an axes-level legend obscured the d <= 0.05 bars.
    fig.legend(
        handles=[
            Patch(facecolor=BLUE, label="Observed"),
            Patch(facecolor=ORANGE, label="Circular-shift null mean"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, 0.995),
        ncol=2,
    )
    for bars_group in (obs_bars, null_bars):
        for bar in bars_group:
            axes[1].text(bar.get_x()+bar.get_width()/2, bar.get_height()+1.5,
                         f"{bar.get_height():.1f}", ha="center", fontsize=7)
    save(fig, OUT, "homologous_offset", layout_rect=(0, 0, 1, 0.88))

    # Orientation labels are raw BEDPE geometries, not authoritative SV classes.
    # Plot the rates directly and annotate their ratio so readers can see both
    # the absolute frequency and the enrichment magnitude.
    orient = read(DATA / "orientation.tsv")
    orient = orient[(orient.scope == "genome") & orient.metric.eq("same_ir_paired_arm_breakpoint")]
    order = ["++", "+-", "-+", "--"]
    orient = orient.set_index("orientation_stratum").reindex(order).dropna(subset=["observed_null_enrichment"])
    fig, ax = plt.subplots(figsize=(7.8, 4.8))
    x = np.arange(len(orient)); width = 0.34
    observed = orient.observed_tumor_weighted_value.to_numpy()*100
    expected = orient.null_mean.to_numpy()*100
    lower = orient.null_p2_5.to_numpy()*100
    upper = orient.null_p97_5.to_numpy()*100
    observed_bars = ax.bar(x-width/2, observed, width, color=BLUE, label="Observed")
    expected_bars = ax.bar(x+width/2, expected, width, color=ORANGE,
                           label="Circular-shift null mean")
    ax.errorbar(x+width/2, expected, yerr=np.vstack([expected-lower, upper-expected]),
                fmt="none", color="black", capsize=2, linewidth=0.8)
    ax.set_yscale("log")
    ax.set(
        ylabel="Tumor-weighted same-IR paired event rate (%)",
        xticks=x,
        xticklabels=orient.index,
        ylim=(0.015, 100),
        title="TCGA SV same-IR paired-arm enrichment by BEDPE orientation",
    )
    ax.legend(loc="upper center", ncol=2)
    for bars_group, values in ((observed_bars, observed), (expected_bars, expected)):
        for bar, value in zip(bars_group, values):
            ax.text(
                bar.get_x() + bar.get_width()/2,
                value*1.18,
                percent_label(value),
                ha="center",
                va="bottom",
                fontsize=7,
            )
    for index, (hi, enrichment) in enumerate(
        zip(np.maximum.reduce([observed, expected, upper]), orient.observed_null_enrichment)
    ):
        ax.text(
            index,
            hi*2.0,
            enrichment_label(enrichment),
            ha="center",
            va="bottom",
            fontsize=8,
            fontweight="bold",
        )
    save(fig, OUT, "orientation_stratified")


if __name__ == "__main__":
    main()
