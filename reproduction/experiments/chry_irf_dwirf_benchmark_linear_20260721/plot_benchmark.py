#!/usr/bin/env python3
"""Plot chrY IRF/DW-IRF benchmark summaries as paper-ready PNGs."""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


def as_float(value: object) -> float | None:
    text = str(value).strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def add_old_censored_points(rows: list[dict[str, str]], old_summary: Path) -> None:
    for row in read_rows(old_summary):
        if row.get("method") != "IRF original":
            continue
        max_l = int(float(row["max_lookback_bp"]))
        if max_l < 500_000:
            continue
        rows.append(
            {
                **row,
                "benchmark": "linear_runtime",
                "source": "previous_timeout",
                "timed_out": "True",
                "returncode": "124",
            }
        )


def setup_matplotlib():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 10,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 9,
            "figure.dpi": 180,
            "savefig.dpi": 300,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": "#d8dee8",
            "grid.linewidth": 0.7,
            "grid.alpha": 0.55,
        }
    )
    return plt


def split_linear(rows: list[dict[str, str]]) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    linear = [r for r in rows if r.get("benchmark") == "linear_runtime"]
    par = [r for r in rows if r.get("benchmark") == "parallelizability"]
    return linear, par


def plot_runtime(plt, rows: list[dict[str, str]], out: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    colors = {"IRF original": "#D04E4E", "DW-IRF": "#2E6F9E"}
    labels = {"IRF original": "Original IRF", "DW-IRF": "DW-IRF sweep, 8 workers"}
    for method in ("IRF original", "DW-IRF"):
        sub = [r for r in rows if r.get("method") == method and (method == "IRF original" or r.get("parallelism") == "8")]
        sub.sort(key=lambda r: int(float(r["max_spacer_bp"])))
        xs = [int(float(r["max_spacer_bp"])) / 1000 for r in sub]
        ys = [(as_float(r.get("runtime_seconds")) or 0.0) / 3600 for r in sub]
        censored = [str(r.get("timed_out", "")).lower() == "true" or str(r.get("returncode", "")) == "124" for r in sub]
        solid_x = [x for x, c in zip(xs, censored) if not c]
        solid_y = [y for y, c in zip(ys, censored) if not c]
        if solid_x:
            ax.plot(solid_x, solid_y, color=colors[method], linewidth=2.2, marker="o", markersize=4.5, label=labels[method])
        censor_x = [x for x, c in zip(xs, censored) if c]
        censor_y = [y for y, c in zip(ys, censored) if c]
        if censor_x:
            ax.scatter(censor_x, censor_y, marker="^", s=46, color=colors[method], label=f"{labels[method]} timeout")
    ax.set_xlabel("Max spacer / lookback / largest D (kb)")
    ax.set_ylabel("Runtime (hours)")
    ax.set_title("chrY Runtime Scaling")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def plot_memory(plt, rows: list[dict[str, str]], out: Path) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    colors = {"IRF original": "#D04E4E", "DW-IRF": "#2E6F9E"}
    labels = {"IRF original": "Original IRF", "DW-IRF": "DW-IRF sweep, 8 workers"}
    for method in ("IRF original", "DW-IRF"):
        sub = [r for r in rows if r.get("method") == method and (method == "IRF original" or r.get("parallelism") == "8")]
        sub.sort(key=lambda r: int(float(r["max_spacer_bp"])))
        xs = [int(float(r["max_spacer_bp"])) / 1000 for r in sub]
        ys = [(as_float(r.get("peak_rss_mb")) or math.nan) / 1024 for r in sub]
        ax.plot(xs, ys, color=colors[method], linewidth=2.2, marker="o", markersize=4.5, label=labels[method])
    ax.set_xlabel("Max spacer / lookback / largest D (kb)")
    ax.set_ylabel("Peak RSS (GB)")
    ax.set_title("chrY Peak Memory")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def plot_parallelism(plt, rows: list[dict[str, str]], out_speed: Path, out_mem: Path) -> None:
    sub = [r for r in rows if r.get("method") == "DW-IRF"]
    sub.sort(key=lambda r: int(float(r["parallelism"])))
    workers = [int(float(r["parallelism"])) for r in sub]
    runtimes = [(as_float(r["runtime_seconds"]) or math.nan) / 3600 for r in sub]
    mem = [(as_float(r["peak_rss_mb"]) or math.nan) / 1024 for r in sub]
    if not workers:
        return
    baseline = runtimes[0]
    speedup = [baseline / y if y and not math.isnan(y) else math.nan for y in runtimes]
    efficiency = [s / w for s, w in zip(speedup, workers)]

    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    ax.plot(workers, speedup, color="#2E6F9E", marker="o", linewidth=2.2, label="Measured speedup")
    ax.plot(workers, workers, color="#A0A8B8", linestyle="--", linewidth=1.4, label="Ideal")
    ax.set_xlabel("DW-IRF worker processes")
    ax.set_ylabel("Speedup vs 1 worker")
    ax.set_title("DW-IRF Parallel Speedup")
    ax.set_xticks(workers)
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, loc="upper left")
    ax2 = ax.twinx()
    ax2.plot(workers, efficiency, color="#63A56E", marker="s", linewidth=1.8, label="Efficiency")
    ax2.set_ylabel("Parallel efficiency")
    ax2.set_ylim(0, 1.1)
    fig.tight_layout()
    fig.savefig(out_speed)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    ax.plot(workers, runtimes, color="#2E6F9E", marker="o", linewidth=2.2, label="Runtime")
    ax.set_xlabel("DW-IRF worker processes")
    ax.set_ylabel("Runtime (hours)")
    ax.set_title("DW-IRF Runtime vs Workers")
    ax.set_xticks(workers)
    ax.set_ylim(bottom=0)
    ax2 = ax.twinx()
    ax2.plot(workers, mem, color="#A66847", marker="s", linewidth=1.8, label="Peak RSS")
    ax2.set_ylabel("Peak RSS (GB)")
    ax2.set_ylim(bottom=0)
    fig.tight_layout()
    fig.savefig(out_mem)
    plt.close(fig)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exp-dir", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--old-summary", type=Path, default=Path(__file__).resolve().parents[1] / "chry_irf_vs_dwirf_runtime_20260717" / "runtime_summary.tsv")
    args = p.parse_args()
    rows = read_rows(args.exp_dir / "runtime_summary.tsv")
    add_old_censored_points(rows, args.old_summary)
    linear, par = split_linear(rows)
    plots = args.exp_dir / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    plt = setup_matplotlib()
    plot_runtime(plt, linear, plots / "chrY_runtime_linear_max_spacer.png")
    plot_memory(plt, linear, plots / "chrY_memory_linear_max_spacer.png")
    plot_parallelism(
        plt,
        par,
        plots / "chrY_dwirf_parallel_speedup.png",
        plots / "chrY_dwirf_parallel_runtime_memory.png",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
