#!/usr/bin/env python3
"""Direct compact DW-IRF sweep analysis.

This script is intentionally coordinate-only: it combines per-D parsed_calls.tsv
files, filters by minimum arm length, exact-deduplicates, removes only fully
contained calls, and makes simple summary plots. It never constructs union IRs
from overlapping calls.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics as stats
import sys
import time
from dataclasses import dataclass
from pathlib import Path

csv.field_size_limit(sys.maxsize)

FIELDS = [
    "raw_call_id",
    "D",
    "W",
    "interval_size",
    "chrom",
    "left_start",
    "left_end",
    "right_start",
    "right_end",
    "arm_len_left",
    "arm_len_right",
    "min_arm_len",
    "mean_arm_len",
    "spacer_len",
    "identity",
    "indel_pct",
    "score",
    "orientation",
    "source_run",
    "raw_line_id",
]


@dataclass
class Call:
    idx: int
    row: dict[str, str]
    key: tuple
    call_id: str
    orient: str
    ls: int
    le: int
    rs: int
    re: int
    min_arm: int
    mean_arm: float
    spacer: int
    identity: float
    score: float
    total_len: int


def as_int(x: object, default: int = 0) -> int:
    try:
        if x in (None, "", "NA"):
            return default
        return int(float(str(x)))
    except Exception:
        return default


def as_float(x: object, default: float = 0.0) -> float:
    try:
        if x in (None, "", "NA"):
            return default
        return float(str(x))
    except Exception:
        return default


def run_key(p: Path) -> int:
    try:
        return int(p.name.split("_", 1)[0][1:])
    except Exception:
        return 10**18


def rank_tuple(c: Call) -> tuple:
    return (-c.min_arm, -c.score, -c.total_len, c.idx)


def contained(a: Call, b: Call, tol: int = 0) -> bool:
    return (
        a.orient == b.orient
        and a.ls >= b.ls - tol
        and a.le <= b.le + tol
        and a.rs >= b.rs - tol
        and a.re <= b.re + tol
    )


def run_dirs(runs_root: Path) -> list[Path]:
    return sorted(
        [p for p in runs_root.iterdir() if p.is_dir() and p.name.startswith("D")],
        key=run_key,
    )


def compact_collect(runs_root: Path, tables: Path, min_arm: int) -> tuple[Path, int, int]:
    out = tables / f"all_arm{min_arm}_calls_compact.tsv"
    total = kept = 0
    t0 = time.time()
    with out.open("w", newline="") as oh:
        writer = csv.DictWriter(oh, delimiter="\t", fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        for n, rd in enumerate(run_dirs(runs_root), 1):
            parsed = rd / "parsed_calls.tsv"
            if not parsed.exists():
                continue
            with parsed.open(newline="", errors="replace") as ih:
                reader = csv.DictReader(ih, delimiter="\t")
                for row in reader:
                    total += 1
                    if as_int(row.get("min_arm_len")) < min_arm:
                        continue
                    kept += 1
                    writer.writerow({f: row.get(f, "") for f in FIELDS})
            if n % 1000 == 0:
                print(
                    f"compact_progress\trun_dirs={n}\ttotal_raw_seen={total}"
                    f"\tarm_min_written={kept}\telapsed={time.time()-t0:.1f}",
                    flush=True,
                )
    print(
        f"compact_done\ttotal_raw_seen={total}\tarm_min_written={kept}"
        f"\tout={out}\telapsed={time.time()-t0:.1f}",
        flush=True,
    )
    return out, total, kept


def load_calls(path: Path) -> list[Call]:
    calls: list[Call] = []
    with path.open(newline="") as ih:
        reader = csv.DictReader(ih, delimiter="\t")
        for idx, row in enumerate(reader, 1):
            ls = as_int(row.get("left_start"))
            le = as_int(row.get("left_end"))
            rs = as_int(row.get("right_start"))
            re = as_int(row.get("right_end"))
            min_arm = as_int(row.get("min_arm_len"))
            mean_arm = as_float(row.get("mean_arm_len"), float(min_arm))
            spacer = as_int(row.get("spacer_len"))
            identity = as_float(row.get("identity"))
            score = as_float(row.get("score"))
            orient = row.get("orientation") or "+/-"
            total_len = max(0, le - ls) + max(0, re - rs)
            key = (orient, ls, le, rs, re)
            calls.append(
                Call(
                    idx,
                    row,
                    key,
                    row.get("raw_call_id") or f"CALL_{idx}",
                    orient,
                    ls,
                    le,
                    rs,
                    re,
                    min_arm,
                    mean_arm,
                    spacer,
                    identity,
                    score,
                    total_len,
                )
            )
    return calls


def exact_dedup(calls: list[Call]) -> list[Call]:
    best: dict[tuple, Call] = {}
    for call in calls:
        old = best.get(call.key)
        if old is None or rank_tuple(call) < rank_tuple(old):
            best[call.key] = call
    dedup = list(best.values())
    dedup.sort(key=lambda c: c.idx)
    return dedup


def contained_filter(calls: list[Call], bin_size: int, tolerance: int) -> tuple[list[Call], list[tuple[Call, Call]]]:
    kept: list[Call] = []
    removed: list[tuple[Call, Call]] = []
    index: dict[tuple[str, int], list[Call]] = {}
    t0 = time.time()
    for n, call in enumerate(sorted(calls, key=rank_tuple), 1):
        b0 = call.ls // bin_size
        container = None
        for candidate in index.get((call.orient, b0), []):
            if contained(call, candidate, tolerance):
                container = candidate
                break
        if container is None:
            kept.append(call)
            for b in range(call.ls // bin_size, call.le // bin_size + 1):
                index.setdefault((call.orient, b), []).append(call)
        else:
            removed.append((call, container))
        if n % 100000 == 0:
            print(
                f"containment_progress\tchecked={n}\tkept={len(kept)}"
                f"\tremoved={len(removed)}\telapsed={time.time()-t0:.1f}",
                flush=True,
            )
    kept.sort(key=lambda c: c.idx)
    removed.sort(key=lambda x: x[0].idx)
    return kept, removed


def write_calls(path: Path, calls: list[Call], status: str | None = None) -> None:
    fields = FIELDS + (["contained_filter_status"] if status else [])
    with path.open("w", newline="") as oh:
        writer = csv.DictWriter(oh, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for call in calls:
            row = {f: call.row.get(f, "") for f in FIELDS}
            if status:
                row["contained_filter_status"] = status
            writer.writerow(row)


def write_removed(path: Path, removed: list[tuple[Call, Call]]) -> None:
    fields = FIELDS + ["removed_reason", "contained_in_call_id"]
    with path.open("w", newline="") as oh:
        writer = csv.DictWriter(oh, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for call, container in removed:
            row = {f: call.row.get(f, "") for f in FIELDS}
            row["removed_reason"] = "both_arms_contained_in_better_or_equal_call"
            row["contained_in_call_id"] = container.call_id
            writer.writerow(row)


def write_frequency_table(path: Path, values: list[float], bins: list[float], label: str) -> None:
    with path.open("w", newline="") as oh:
        writer = csv.writer(oh, delimiter="\t", lineterminator="\n")
        writer.writerow([f"{label}_bin_start", f"{label}_bin_end", "count"])
        for lo, hi in zip(bins[:-1], bins[1:]):
            writer.writerow([int(lo), int(hi), sum(lo <= v < hi for v in values)])
        writer.writerow([int(bins[-1]), "inf", sum(v >= bins[-1] for v in values)])


def maybe_plots(out_dir: Path, kept: list[Call], long_threshold: int) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        (out_dir / "plots" / "PLOTS_NOT_CREATED.txt").write_text(f"matplotlib unavailable: {exc}\n")
        return

    plots = out_dir / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    arms = [c.mean_arm for c in kept]
    spacers = [c.spacer for c in kept]
    if not arms:
        return

    arm_bins = [1000, 2000, 5000, 10000, 50000, 100000, 250000, 500000, 1000000]
    spacer_bins = [0, 10000, 100000, 1000000, 5000000, 10000000, 20000000, 40000000, 80000000]
    write_frequency_table(out_dir / "tables" / "mean_arm_length_frequency_table.tsv", arms, arm_bins, "mean_arm_length")
    write_frequency_table(out_dir / "tables" / "spacer_length_frequency_table.tsv", spacers, spacer_bins, "spacer_length")

    plt.figure(figsize=(9, 5))
    plt.hist(arms, bins=arm_bins + [max(max(arms), arm_bins[-1]) + 1], log=True, edgecolor="black")
    plt.xscale("log")
    plt.xlabel("Mean arm length (bp)")
    plt.ylabel("IR count (log)")
    plt.title("Contained-filtered DW-IRF calls: arm length")
    plt.tight_layout()
    plt.savefig(plots / "mean_arm_length_frequency.png", dpi=180)
    plt.close()

    plt.figure(figsize=(9, 5))
    plt.hist(spacers, bins=spacer_bins + [max(max(spacers), spacer_bins[-1]) + 1], log=True, edgecolor="black")
    plt.xscale("symlog", linthresh=10000)
    plt.xlabel("Spacer length (bp)")
    plt.ylabel("IR count (log)")
    plt.title("Contained-filtered DW-IRF calls: spacer length")
    plt.tight_layout()
    plt.savefig(plots / "spacer_length_frequency.png", dpi=180)
    plt.close()

    step = max(1, len(kept) // 250000)
    sample = kept[::step]
    plt.figure(figsize=(7, 6))
    plt.scatter([c.spacer for c in sample], [c.mean_arm for c in sample], s=2, alpha=0.35)
    plt.xscale("symlog", linthresh=10000)
    plt.yscale("log")
    plt.xlabel("Spacer length (bp)")
    plt.ylabel("Mean arm length (bp)")
    plt.title("Spacer vs arm length")
    plt.tight_layout()
    plt.savefig(plots / "spacer_vs_mean_arm_length_dotplot.png", dpi=180)
    plt.close()

    long_calls = [c for c in kept if c.mean_arm >= long_threshold]
    if long_calls:
        chrom_len = max(max(c.le, c.re) for c in long_calls)
        lane_h = 0.8
        fig_h = max(5, min(18, 0.22 * len(long_calls) + 2))
        plt.figure(figsize=(14, fig_h))
        for y, call in enumerate(sorted(long_calls, key=lambda c: (c.ls, c.rs))):
            plt.plot([call.ls, call.le], [y, y], lw=4, color="#2c7fb8")
            plt.plot([call.rs, call.re], [y, y], lw=4, color="#f03b20")
            plt.plot([(call.le + call.ls) / 2, (call.re + call.rs) / 2], [y, y], lw=0.7, color="0.55", alpha=0.6)
        plt.xlim(0, chrom_len * 1.02)
        plt.yticks([])
        plt.xlabel("chrY coordinate (bp)")
        plt.title(f"DW-IRF calls with mean arm length >= {long_threshold:,} bp")
        plt.tight_layout()
        plt.savefig(plots / f"chry_ir_positions_mean_arm_ge{long_threshold}.png", dpi=180)
        plt.close()


def summarize_values(values: list[float]) -> dict[str, float | None]:
    if not values:
        return {"min": None, "median": None, "max": None}
    return {"min": min(values), "median": stats.median(values), "max": max(values)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs-root", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--min-arm-len", type=int, default=1000)
    parser.add_argument("--containment-tolerance-bp", type=int, default=0)
    parser.add_argument("--containment-bin-size", type=int, default=100000)
    parser.add_argument("--long-arm-threshold", type=int, default=250000)
    args = parser.parse_args()

    start = time.time()
    tables = args.out_dir / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "plots").mkdir(parents=True, exist_ok=True)

    compact_path, total_raw, arm_min = compact_collect(args.runs_root, tables, args.min_arm_len)
    calls = load_calls(compact_path)
    print(f"loaded_arm_min_calls\t{len(calls)}", flush=True)
    dedup = exact_dedup(calls)
    print(f"exact_dedup_calls\t{len(dedup)}\tremoved_exact_duplicates\t{len(calls)-len(dedup)}", flush=True)
    write_calls(tables / f"all_arm{args.min_arm_len}_exact_dedup_compact.tsv", dedup)
    kept, removed = contained_filter(dedup, args.containment_bin_size, args.containment_tolerance_bp)
    kept_path = tables / f"all_arm{args.min_arm_len}_contained_filtered_compact.tsv"
    removed_path = tables / "contained_removed_calls_compact.tsv"
    write_calls(kept_path, kept, "kept")
    write_removed(removed_path, removed)
    maybe_plots(args.out_dir, kept, args.long_arm_threshold)

    summary = {
        "raw_calls_seen": total_raw,
        f"arm_ge_{args.min_arm_len}_calls": arm_min,
        "exact_dedup_calls": len(dedup),
        "exact_duplicates_removed": len(calls) - len(dedup),
        "contained_filtered_final_count": len(kept),
        "contained_removed_calls": len(removed),
        "no_overlap_union_clustering_used": True,
        "containment_definition": "remove A only if both left and right arms are contained in a better/equal same-orientation call",
        "arm_length_summary": summarize_values([c.mean_arm for c in kept]),
        "spacer_length_summary": summarize_values([c.spacer for c in kept]),
        "identity_summary": summarize_values([c.identity for c in kept]),
        "elapsed_seconds": time.time() - start,
        "outputs": {
            "kept": str(kept_path),
            "removed": str(removed_path),
            "arm_min": str(compact_path),
        },
    }
    (args.out_dir / "compact_filter_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (args.out_dir / "compact_filter_summary.md").write_text(
        "\n".join(["# Compact DW-IRF Direct Analysis", "", *[f"- {k}: {v}" for k, v in summary.items()]]) + "\n"
    )
    print("summary\t" + json.dumps(summary, sort_keys=True), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
