#!/usr/bin/env python3
"""Plot synthetic IR recovery, runtime, and call burden for method validation."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, ORANGE, read, require_finite, save, plt

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"


def main() -> None:
    recovery = read(DATA / "recovery.tsv")
    overall = recovery[recovery.stratum.eq("method+background")].copy()
    overall["label"] = overall.method + "\n" + overall.background

    # Strict recovery includes Wilson 95% confidence intervals.
    fig, ax = plt.subplots(figsize=(6.6, 4.1))
    x = np.arange(len(overall))
    y = overall.recall_strict.to_numpy()
    err = np.vstack([y - overall.recall_strict_wilson95_low, overall.recall_strict_wilson95_high - y])
    bars = ax.bar(x, y, color=[BLUE if m == "DW-IRF" else ORANGE for m in overall.method])
    ax.errorbar(x, y, yerr=err, fmt="none", color="black", capsize=3, linewidth=0.8)
    ax.set(ylabel="Strict recall", xticks=x, xticklabels=overall.label, ylim=(0.9, 1.01))
    for bar, row in zip(bars, overall.itertuples()):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.002,
                f"{row.recovered_strict_n}/{row.truth_n}", ha="center", fontsize=7)
    save(fig, OUT, "strict_recall")

    # Arm-length sensitivity isolates the short-arm failures.
    arm = recovery[recovery.stratum.eq("method+background+arm_length")].copy()
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    for (method, background), part in arm.groupby(["method", "background"]):
        part = part.sort_values("arm_length")
        ax.plot(part.arm_length / 1000, part.recall_strict, "o-", label=f"{method}, {background}")
    ax.set(xlabel="Inserted arm length (kb)", ylabel="Strict recall", ylim=(0.7, 1.02))
    ax.legend(fontsize=7)
    save(fig, OUT, "recall_by_arm_length")

    # Runtime is descriptive because DW-IRF used 15 distance sweeps per background.
    runtime = read(DATA / "runtime.tsv")
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    labels = runtime.method + "\n" + runtime.background
    ax.bar(np.arange(len(runtime)), runtime.runtime_seconds_total,
           color=[BLUE if m == "DW-IRF" else ORANGE for m in runtime.method])
    ax.set(ylabel="Total runtime (seconds)", xticks=np.arange(len(runtime)), xticklabels=labels)
    save(fig, OUT, "runtime")

    # Deduplicated call burden summarizes off-target reporting relative to truth loci.
    burden = read(DATA / "call_burden.tsv")
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    labels = burden.method + "\n" + burden.background
    bars = ax.bar(np.arange(len(burden)), burden.dedup_scored_calls,
                  color=[BLUE if m == "DW-IRF" else ORANGE for m in burden.method])
    ax.axhline(192, color="black", linestyle="--", linewidth=0.8, label="Truth loci")
    ax.set(ylabel="Deduplicated scored calls", xticks=np.arange(len(burden)), xticklabels=labels)
    ax.legend()
    for bar in bars:
        ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()+3, f"{bar.get_height():.0f}", ha="center", fontsize=7)
    save(fig, OUT, "call_burden")

    # Orientation-aware P1 validation distinguishes inverted alignment support
    # from direct support. The hs1 liftOver and curated rows use plus-strand
    # interval extractions and therefore are coordinate-convention cross-checks.
    p1 = read(DATA / "chry_p1_dnadiff.tsv")
    require_finite(p1, ["ir_support_fraction_of_1to1_alignment", "direct_support_fraction_of_1to1_alignment"],
                   "chrY P1 orientation audit")
    labels = ["hg38 literature P1", "hs1 liftOver intervals", "hs1 curated P1"]
    x = np.arange(len(p1))
    inverted = p1.ir_support_fraction_of_1to1_alignment.to_numpy()*100
    direct = p1.direct_support_fraction_of_1to1_alignment.to_numpy()*100
    fig, ax = plt.subplots(figsize=(7.2, 4.3))
    ax.bar(x, inverted, color=BLUE, label="Inverted support")
    ax.bar(x, direct, bottom=inverted, color=ORANGE, label="Direct support")
    ax.set(ylabel="One-to-one aligned bases (%)", xticks=x, xticklabels=labels, ylim=(0, 106))
    ax.tick_params(axis="x", rotation=15)
    ax.legend()
    for xi, value in enumerate(inverted):
        ax.text(xi, min(value+2, 101), f"{value:.1f}% inverted", ha="center", fontsize=7)
    save(fig, OUT, "chry_p1_orientation_support")


if __name__ == "__main__":
    main()
