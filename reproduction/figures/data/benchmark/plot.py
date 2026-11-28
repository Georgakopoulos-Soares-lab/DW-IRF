#!/usr/bin/env python3
"""Plot chrY runtime, memory, and parallel scaling from compact benchmark data."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, GRAY, ORANGE, RED, read, require_finite, save, plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"


def main() -> None:
    runtime = read(DATA / "runtime.tsv")
    parallel = read(DATA / "parallel.tsv")
    require_finite(runtime, ["max_spacer_kb", "runtime_hours", "peak_rss_gb"], "chrY benchmark")
    require_finite(parallel, ["workers", "runtime_hours", "peak_rss_gb", "speedup", "efficiency"], "parallel benchmark")

    # Runtime and peak-memory curves compare original IRF with eight-worker DW-IRF.
    for column, ylabel, stem, title in [
        ("runtime_hours", "Runtime (hours)", "runtime_scaling", "chrY runtime scaling"),
        ("peak_rss_gb", "Peak RSS (GB)", "memory_scaling", "chrY memory scaling"),
    ]:
        fig, ax = plt.subplots(figsize=(6.8, 4.1))
        for method, color in [("IRF original", GRAY), ("DW-IRF", BLUE)]:
            part = runtime[runtime.method.eq(method)].sort_values("max_spacer_kb")
            is_timeout = part.timeout.astype(str).str.lower().eq("true")
            if method == "IRF original":
                # Keep original IRF as one continuous series: completed runs are
                # circles, and timeout-censored runs are triangles on the same line.
                observed = part[~is_timeout]
                censored = part[is_timeout]
                ax.plot(part.max_spacer_kb, part[column], "-", color=color)
                ax.scatter(observed.max_spacer_kb, observed[column], marker="o", s=18, color=color)
                if not censored.empty:
                    ax.scatter(censored.max_spacer_kb, censored[column], marker="^", s=37, color=color)
            else:
                ax.plot(part.max_spacer_kb, part[column], "o-", color=color)
        ax.set(title=title, xlabel="Maximum search distance (kb)", ylabel=ylabel)
        if stem == "runtime_scaling":
            ax.axhline(24.0, color=ORANGE, linestyle=":", linewidth=1.2, alpha=0.75, zorder=0)
            ax.set_ylim(top=31.0)
            ax.annotate(
                "timeout = 24 hr",
                xy=(runtime.max_spacer_kb.max(), 24.0),
                xytext=(-4, 4),
                textcoords="offset points",
                ha="right",
                va="bottom",
                color=ORANGE,
                fontsize=6,
            )
        elif stem == "memory_scaling":
            ax.set_ylim(top=3.0)
        legend_handles = [
            Line2D([0], [0], color=GRAY, marker="o", linewidth=1.6, markersize=4,
                   label="IRF original"),
            Line2D([0], [0], color=GRAY, marker="^", linestyle="None", markersize=4,
                   label="24 hr timeout IRF original"),
            Line2D([0], [0], color=BLUE, marker="o", linewidth=1.6, markersize=4,
                   label="DW-IRF"),
        ]
        if stem in {"runtime_scaling", "memory_scaling"}:
            ax.legend(
                handles=legend_handles,
                loc="upper center",
                bbox_to_anchor=(0.5, 0.99),
                ncol=3,
                fontsize=8,
                handlelength=1.6,
                columnspacing=1.0,
                borderaxespad=0.2,
            )
        else:
            ax.legend(handles=legend_handles, loc="upper right")
        save(fig, OUT, stem)

    # Parallel speedup is measured at a fixed 200-kb maximum spacer.
    fig, ax = plt.subplots(figsize=(5.8, 4.0))
    ax.plot(parallel.workers, parallel.speedup, "o-", color=BLUE, label="Measured")
    ax.plot(parallel.workers, parallel.workers, "--", color=GRAY, label="Ideal")
    ax.set(title="DW-IRF parallel scaling", xlabel="Workers", ylabel="Speedup", xticks=parallel.workers)
    ax2 = ax.twinx()
    ax2.plot(
        parallel.workers,
        100.0 * parallel.efficiency,
        "D:",
        color=ORANGE,
        label="Efficiency per worker",
        markersize=3.5,
    )
    ax2.set_ylabel("Efficiency per worker (%)")
    ax2.set_ylim(90, 101)
    handles, labels = ax.get_legend_handles_labels()
    handles2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(handles + handles2, labels + labels2, loc="lower right", fontsize=9)
    save(fig, OUT, "parallel_speedup")

    # Runtime and aggregate peak RSS show the compute-memory tradeoff with workers.
    fig, ax = plt.subplots(figsize=(5.8, 4.0))
    ax.plot(parallel.workers, parallel.runtime_hours, "o-", color=BLUE)
    ax.set(
        title="DW-IRF runtime-memory tradeoff",
        xlabel="Workers",
        ylabel="Runtime (hours)",
        xticks=parallel.workers,
    )
    ax2 = ax.twinx()
    ax2.plot(parallel.workers, parallel.peak_rss_gb, "s-", color=RED)
    ax2.set_ylabel("Peak RSS (GB)")
    save(fig, OUT, "parallel_runtime_memory")


if __name__ == "__main__":
    main()
