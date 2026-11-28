#!/usr/bin/env python3
"""Plot PAV inversion boundary enrichment, size effects, and homologous offsets."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, CHROMS, GRAY, ORANGE, read, require_finite, save, plt, BREAKPOINT_CATEGORY_METRICS, BREAKPOINT_CATEGORY_TICKLABELS, BREAKPOINT_CATEGORY_NOTE, plot_breakpoint_category_enrichment

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"
SIZE_ORDER = ["50_999bp", "1kb_9999bp", "10kb_99999bp", "100kb_999999bp", "ge_1Mb"]
SIZE_LABELS = ["50 bp-1 kb", "1-10 kb", "10-100 kb", "100 kb-1 Mb", ">=1 Mb"]


def draw_interval(ax, x, lower, upper, cap_width=0.035) -> None:
    """Draw stored interval endpoints without assuming they contain the mean."""
    ax.vlines(x, lower, upper, color="black", linewidth=0.8)
    ax.hlines(lower, x-cap_width, x+cap_width, color="black", linewidth=0.8)
    ax.hlines(upper, x-cap_width, x+cap_width, color="black", linewidth=0.8)


def main() -> None:
    sizes = read(DATA / "by_size.tsv")
    counts = read(DATA / "size_counts.tsv")

    # Genome-wide event rates use equal individual weight and 1,000 linked-pair
    # circular shifts. Error bars are the 95% predictive null intervals.
    genome = read(DATA / "breakpoint_categories.tsv").set_index('metric').loc[BREAKPOINT_CATEGORY_METRICS].reset_index()
    require_finite(genome, ["observed_value", "null_mean", "null_p2_5", "null_p97_5"],
                   "HPRC inversion genome-wide enrichment")
    x = np.arange(3); width = 0.36
    fig, ax = plt.subplots(figsize=(8.4, 5.3))
    observed = genome.observed_value.to_numpy()*100
    expected = genome.null_mean.to_numpy()*100
    lo = genome["null_p2_5"].to_numpy()*100
    hi = genome["null_p97_5"].to_numpy()*100
    obs_bars = ax.bar(x-width/2, observed, width, color=BLUE, label="Observed")
    null_bars = ax.bar(x+width/2, expected, width, color=ORANGE,
                       label="Circular-shift null mean")
    ax.errorbar(x+width/2, expected, yerr=np.vstack([expected-lo, hi-expected]),
                fmt="none", color="black", capsize=2, linewidth=0.8)
    ax.set(ylabel="Individual-weighted inversion rate (%)", xticks=x,
           xticklabels=BREAKPOINT_CATEGORY_TICKLABELS, ylim=(0, 104),
           title="HPRC PAV inversion boundary enrichment (>=50 bp)")
    ax.tick_params(axis='x', labelsize=10)
    ax.legend(fontsize=10)
    for bars in (obs_bars, null_bars):
        for bar in bars:
            ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+1.2,
                    f"{bar.get_height():.2f}", ha="center", fontsize=7)
    fig.text(.5,.045,BREAKPOINT_CATEGORY_NOTE,ha='center',fontsize=7)
    fig.text(.5,.01,'Blue: observed point values. Orange: circular-null means; whiskers: central 95% range of 1,000 shifts.',ha='center',fontsize=7)
    save(fig, OUT, "genomewide_enrichment",layout_rect=(0,.085,1,1))
    plot_breakpoint_category_enrichment(DATA,OUT,'HPRC inversion breakpoint-category enrichment')
    for metric, label, stem, title in [
        ("any_arm", "Any-arm rate", "any_arm_by_size",
         "HPRC PAV inversion any-arm association by inversion span"),
        ("both_arm", "Both-arm rate", "both_arm_by_size",
         "HPRC PAV inversion both-arm association by inversion span"),
        ("same_ir_paired_arm", "Same-IR paired-arm rate", "same_ir_by_size",
         "HPRC PAV inversion same-IR association by inversion span"),
    ]:
        part = sizes[sizes.metric.eq(metric)].set_index("size_bin").reindex(SIZE_ORDER)
        fig, ax = plt.subplots(figsize=(8.4, 4.8)); x = np.arange(5); width = 0.36
        observed = part.observed_value.to_numpy()*100
        expected = part.null_mean.to_numpy()*100
        lo = part["null_ci_2.5"].to_numpy()*100
        hi = part["null_ci_97.5"].to_numpy()*100
        obs_bars = ax.bar(x-width/2, observed, width, color=BLUE, label="Observed")
        ax.bar(x+width/2, expected, width, color=ORANGE,
               label="Circular-shift null mean")
        draw_interval(ax, x+width/2, lo, hi)
        upper_limit = max(np.nanmax(observed), np.nanmax(hi), 1.0)*1.13
        ax.set(ylabel=f"{label} (%)", xticks=x, xticklabels=SIZE_LABELS,
               ylim=(0, upper_limit), title=title)
        ax.tick_params(axis="x", rotation=18)
        ax.legend()
        for bar, n in zip(obs_bars, part.pooled_denominator):
            ax.annotate(
                f"n={int(n)}",
                (bar.get_x()+bar.get_width()/2, max(bar.get_height(), 0)),
                xytext=(0, 4),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7,
            )
        save(fig, OUT, stem)

    # Homology uses minimum event-level d for multiply matched inversions. The
    # error bars are Monte Carlo confidence intervals for the estimated null
    # mean, not predictive iteration intervals; the latter are broad because
    # null same-IR matches are sparse and remain available in the audit table.
    hom = read(DATA / "homology.tsv")
    audit = read(DATA / "homology_null_audit.tsv")
    paired_n = (
        sizes[sizes.metric.eq("same_ir_paired_arm")]
        .set_index("size_bin")
        .reindex(SIZE_ORDER)["pooled_positive"]
    )
    fig, axes = plt.subplots(2, 1, figsize=(8.8, 7.4), sharex=True)
    fig.suptitle("HPRC PAV inversion breakpoint homology by inversion span")
    x = np.arange(5)
    for ax, metric, ylabel, panel_title, scale, value_format in [
        (axes[0], "median_d", "Median normalized offset d",
         "Median homologous offset", 1.0, ".3f"),
        (axes[1], "fraction_d_le_0.05", "Same-IR events with d <= 0.05 (%)",
         "Breakpoints within 5% of homologous arm position", 100.0, ".1f"),
    ]:
        part = hom[hom.metric.eq(metric) & hom.size_bin.isin(SIZE_ORDER)].set_index("size_bin").reindex(SIZE_ORDER)
        uncertainty = audit[audit.metric.eq(metric) & audit.size_bin.isin(SIZE_ORDER)].set_index("size_bin").reindex(SIZE_ORDER)
        valid = np.isfinite(part.observed_value.to_numpy())
        require_finite(part.reset_index()[valid], ["observed_value", "null_mean"], f"HPRC inversion {metric}")
        obs = part.observed_value.to_numpy()*scale
        null = part.null_mean.to_numpy()*scale
        lo = uncertainty["null_mean_MC_CI_2.5"].to_numpy()*scale
        hi = uncertainty["null_mean_MC_CI_97.5"].to_numpy()*scale
        width = 0.36
        obs_bars = ax.bar(x-width/2, obs, width, color=BLUE, label="Observed")
        ax.bar(x+width/2, null, width, color=ORANGE,
               label="Circular-shift null mean")
        ax.errorbar(x+width/2, null, yerr=np.vstack([null-lo, hi-null]), fmt="none",
                    color="black", capsize=2, linewidth=0.8)
        finite_top = np.concatenate([obs[np.isfinite(obs)], hi[np.isfinite(hi)]])
        ax.set_ylim(0, max(np.max(finite_top), 1e-6)*1.22)
        ax.set_ylabel(ylabel)
        ax.set_title(panel_title)
        ax.legend()
        for xi, (bar, value, n) in enumerate(zip(obs_bars, obs, paired_n)):
            label_y = value if np.isfinite(value) else 0
            value_label = format(value, value_format) if np.isfinite(value) else "NA"
            suffix = "%" if scale == 100 else ""
            ax.annotate(f"{value_label}{suffix}\nn={int(n)}",
                        (xi-width/2, label_y), xytext=(0, 5),
                        textcoords="offset points", ha="center", fontsize=7,
                        annotation_clip=False)
    axes[1].set(xticks=x, xticklabels=SIZE_LABELS, xlabel="Inversion span")
    axes[1].tick_params(axis="x", rotation=20)
    save(fig, OUT, "homologous_offset_by_size", layout_rect=(0, 0, 1, 0.96))

    # Chromosome same-IR enrichment uses all inversions >=50 bp.
    chrom = read(DATA / "by_chrom.tsv")
    chrom = chrom[(chrom.size_bin == "all_ge_50bp") & (chrom.metric == "same_ir_paired_arm")]
    chrom = chrom.set_index("scope").reindex(CHROMS[:22])
    fig, ax = plt.subplots(figsize=(10.3, 4.4))
    x = np.arange(len(chrom))
    bars = ax.bar(x, chrom.observed_over_null_mean, color=BLUE)
    ax.axhline(1, color=GRAY, linewidth=0.8)
    ax.set_yscale("symlog", linthresh=1)
    for xi, value in enumerate(chrom.observed_over_null_mean):
        if value == 0:
            ax.text(xi, 0.15, "0", ha="center", va="bottom", fontsize=7)
    ax.set(ylabel="Observed / circular null", xticks=np.arange(22),
           xticklabels=[str(i) for i in range(1,23)],
           title="HPRC PAV same-IR inversion enrichment by chromosome")
    save(fig, OUT, "same_ir_by_chrom")


if __name__ == "__main__":
    main()
