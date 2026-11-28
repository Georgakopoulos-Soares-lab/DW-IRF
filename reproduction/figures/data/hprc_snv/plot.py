#!/usr/bin/env python3
"""Plot individual-weighted HPRC SNV enrichment in CHM13v2 IR-arm sequence."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, CHROMS, GRAY, ORANGE, read, require_finite, save, plt

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"


def draw_null_interval(ax, x, lower, upper):
    """Omit missing intervals; retain real zero-valued or degenerate intervals."""
    x, lower, upper = np.broadcast_arrays(
        np.asarray(x, dtype=float), np.asarray(lower, dtype=float), np.asarray(upper, dtype=float)
    )
    valid = np.isfinite(x) & np.isfinite(lower) & np.isfinite(upper)
    if np.any(lower[valid] > upper[valid]):
        raise ValueError("HPRC SNV null interval has reversed endpoints")
    if valid.any():
        xv, lo, hi = x[valid], lower[valid], upper[valid]
        ax.vlines(xv, lo, hi, color=GRAY, linewidth=1)
        ax.hlines(lo, xv-.055, xv+.055, color=GRAY, linewidth=1)
        ax.hlines(hi, xv-.055, xv+.055, color=GRAY, linewidth=1)
    return int(valid.sum())


def main() -> None:
    genome = read(DATA / "genomewide.tsv").iloc[0]
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    bars = ax.bar(["Observed", "Null mean"], [genome.enrichment_individual_mean, genome.null_mean], color=[BLUE, ORANGE])
    draw_null_interval(ax, [1], [genome.null_ci95_low], [genome.null_ci95_high])
    ax.axhline(1, color=GRAY, linewidth=0.8, linestyle='--'); ax.set_ylabel("IR / non-IR SNV density")
    for bar in bars:
        top = bar.get_height()
        if bar is bars[1] and np.isfinite(genome.null_ci95_high):
            top = max(top, genome.null_ci95_high)
        ax.text(bar.get_x()+bar.get_width()/2, top+0.025, f"{bar.get_height():.3f}", ha="center", fontsize=8)
    tops = [genome.enrichment_individual_mean, genome.null_mean, genome.null_ci95_high]
    ax.set_ylim(0, max(v for v in tops if np.isfinite(v))*1.14)
    fig.text(.5,.015,'Whisker: 95% circular-shift null interval only. Dashed line: IR/non-IR = 1.',ha='center',fontsize=7)
    fig.subplots_adjust(bottom=.18)
    save(fig, OUT, "genomewide")

    # Full iteration values show where the individual-weighted observed statistic
    # falls relative to the 1,000 circularly shifted IR-arm masks.
    null = read(DATA / "genomewide_null_iterations.tsv")
    require_finite(null, ["enrichment_individual_mean"], "HPRC SNV genome-wide null")
    fig, ax = plt.subplots(figsize=(6.6, 4.3))
    ax.hist(null.enrichment_individual_mean, bins=35, color=ORANGE, alpha=0.8,
            label="Circular-shift null")
    ax.axvspan(genome.null_ci95_low,genome.null_ci95_high,color=ORANGE,alpha=.15,
               label='95% circular-shift interval')
    for value in [genome.null_ci95_low,genome.null_ci95_high]:
        ax.axvline(value,color=ORANGE,linestyle='--',linewidth=1)
    ax.axvline(genome.enrichment_individual_mean, color=BLUE, linewidth=2,
               label=f"Observed = {genome.enrichment_individual_mean:.3f}")
    ax.set(xlabel="Individual-mean IR / non-IR SNV density", ylabel="Null iterations")
    ax.legend()
    save(fig, OUT, "observed_vs_null")

    # Chromosome statistics retain equal weight per individual and the same null hierarchy.
    chrom = read(DATA / "by_chrom.tsv").set_index("chrom").reindex(CHROMS[:22])
    fig, ax = plt.subplots(figsize=(10.2, 4.4)); x = np.arange(len(chrom))
    ax.plot(x, chrom.enrichment_individual_mean, 'o-', color=BLUE, label='Observed', linewidth=1)
    ax.plot(x, chrom.null_mean, "o-", color=ORANGE, label="Null mean")
    lo=chrom.null_ci95_low.to_numpy(dtype=float);hi=chrom.null_ci95_high.to_numpy(dtype=float)
    valid=np.isfinite(lo)&np.isfinite(hi)
    if np.any(lo[valid]>hi[valid]):raise ValueError('HPRC SNV chromosome null interval has reversed endpoints')
    ax.fill_between(x, np.where(valid,lo,np.nan), np.where(valid,hi,np.nan), where=valid, color=ORANGE, alpha=0.18,
                    label='95% circular-shift interval')
    ax.set(ylabel="IR / non-IR SNV density", xticks=x, xticklabels=[str(i) for i in range(1, 23)]); ax.legend()
    save(fig, OUT, "by_chrom")

    # Substitution classes are an observed-only secondary stratification.
    subs = read(DATA / "substitution_classes.tsv").sort_values("enrichment_individual_mean")
    fig, ax = plt.subplots(figsize=(6.4, 4.1)); y = np.arange(len(subs))
    ax.barh(y, subs.enrichment_individual_mean, color=BLUE)
    ax.axvline(1, color=GRAY, linewidth=0.8)
    ax.set(xlabel="IR / non-IR SNV density", yticks=y, yticklabels=subs.substitution_class)
    save(fig, OUT, "substitution_classes")


if __name__ == "__main__":
    main()
