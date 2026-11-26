#!/usr/bin/env python3
"""Summarize timing buckets for a parallel dense-D DW-IRF shared-cache run."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path


PROFILE_RE = re.compile(r"^\s*([A-Za-z0-9_]+)\s*=\s*(.+?)\s*$")


def as_float(value: object, default: float = 0.0) -> float:
    try:
        if value in ("", None, "NA"):
            return default
        return float(str(value))
    except Exception:
        return default


def as_int(value: object, default: int = 0) -> int:
    try:
        if value in ("", None, "NA"):
            return default
        return int(float(str(value)))
    except Exception:
        return default


def read_tsv_one(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return rows[0] if rows else {}


def parse_profile(run_dir: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    stderr = run_dir / "dw_irf.stderr.txt"
    if not stderr.exists():
        return out
    for line in stderr.read_text(errors="replace").splitlines():
        match = PROFILE_RE.match(line)
        if match:
            out[match.group(1)] = match.group(2)
    return out


def read_json(path: Path) -> dict[str, object]:
    try:
        return json.loads(path.read_text())
    except Exception:
        return {}


def quantiles(values: list[float]) -> dict[str, float]:
    if not values:
        return {"sum": 0.0, "min": 0.0, "median": 0.0, "max": 0.0}
    values = sorted(values)
    mid = len(values) // 2
    median = values[mid] if len(values) % 2 else (values[mid - 1] + values[mid]) / 2.0
    return {"sum": sum(values), "min": values[0], "median": median, "max": values[-1]}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--d-values", required=True, type=Path)
    parser.add_argument("--W", type=int, default=1200)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--post-filter-summary", type=Path)
    args = parser.parse_args()

    d_values = [int(line.strip()) for line in args.d_values.read_text().splitlines() if line.strip()]
    rows: list[dict[str, object]] = []
    for d_value in d_values:
        run_dir = args.output_root / "runs" / f"D{d_value}_W{args.W}"
        profile = parse_profile(run_dir)
        meta = read_json(run_dir / "run_metadata.json")
        stats = read_tsv_one(run_dir / "shared_ir_cache_stats.tsv")
        alignin = as_float(profile.get("wall_ALIGNIN_seconds"))
        alignout = as_float(profile.get("wall_ALIGNOUT_seconds"))
        output = as_float(profile.get("wall_output_seconds"))
        runtime = as_float(meta.get("runtime_seconds"))
        scan_inclusive = as_float(profile.get("wall_seed_scan_inclusive_seconds"))
        scan_filter = max(0.0, scan_inclusive - alignin - alignout - output)
        rows.append({
            "chrom": args.chrom,
            "D": d_value,
            "runtime_seconds": f"{runtime:.6f}",
            "scan_plus_filter_seconds": f"{scan_filter:.6f}",
            "seed_scan_inclusive_seconds": f"{scan_inclusive:.6f}",
            "alignin_seconds": f"{alignin:.6f}",
            "alignout_seconds": f"{alignout:.6f}",
            "scanner_output_seconds": f"{output:.6f}",
            "ALIGNIN_calls": as_int(profile.get("ALIGNIN_narrowbandwrap_calls")),
            "ALIGNOUT_calls": as_int(profile.get("ALIGNOUT_narrowbandwrap_calls")),
            "shared_mmap_attached": as_int(stats.get("shared_mmap_attached")),
            "shared_mmap_overflow_count": as_int(stats.get("shared_mmap_overflow_count")),
            "shared_mmap_records_ready": as_int(stats.get("shared_mmap_records_ready")),
            "shared_mmap_records_evicted_total": as_int(stats.get("shared_mmap_records_evicted_total")),
            "shared_mmap_records_active_after_evict": as_int(stats.get("shared_mmap_records_active_after_evict")),
            "prealign_skip_shared_mmap_strict": as_int(stats.get("prealign_skip_shared_mmap_strict")),
            "prealign_skip_shared_mmap_chain": as_int(stats.get("prealign_skip_shared_mmap_chain")),
        })

    fields = list(rows[0].keys()) if rows else ["chrom", "D"]
    out_tsv = args.output_root / "dense_parallel_time_distribution.tsv"
    with out_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    post_filter_seconds = 0.0
    post_filter_reports = "NA"
    if args.post_filter_summary and args.post_filter_summary.exists():
        summary = read_json(args.post_filter_summary)
        post_filter_seconds = as_float(summary.get("elapsed_seconds"))
        post_filter_reports = str(summary.get("contained_filtered_final_count", "NA"))

    bucket_values = {
        "runtime_seconds": [as_float(r["runtime_seconds"]) for r in rows],
        "scan_plus_filter_seconds": [as_float(r["scan_plus_filter_seconds"]) for r in rows],
        "alignin_seconds": [as_float(r["alignin_seconds"]) for r in rows],
        "alignout_seconds": [as_float(r["alignout_seconds"]) for r in rows],
        "scanner_output_seconds": [as_float(r["scanner_output_seconds"]) for r in rows],
    }
    total_runtime = sum(bucket_values["runtime_seconds"])
    bucket_rows = []
    for name, values in bucket_values.items():
        q = quantiles(values)
        bucket_rows.append({
            "chrom": args.chrom,
            "bucket": name,
            "sum_seconds": f"{q['sum']:.6f}",
            "min_seconds": f"{q['min']:.6f}",
            "median_seconds": f"{q['median']:.6f}",
            "max_seconds": f"{q['max']:.6f}",
            "percent_of_sum_runtime": f"{(100.0 * q['sum'] / total_runtime):.3f}" if total_runtime else "0.000",
        })
    bucket_rows.append({
        "chrom": args.chrom,
        "bucket": "post_alignout_compact_filter_seconds",
        "sum_seconds": f"{post_filter_seconds:.6f}",
        "min_seconds": f"{post_filter_seconds:.6f}",
        "median_seconds": f"{post_filter_seconds:.6f}",
        "max_seconds": f"{post_filter_seconds:.6f}",
        "percent_of_sum_runtime": f"{(100.0 * post_filter_seconds / total_runtime):.3f}" if total_runtime else "0.000",
    })
    bucket_tsv = args.output_root / "dense_parallel_time_bucket_summary.tsv"
    with bucket_tsv.open("w", newline="") as handle:
        fields2 = list(bucket_rows[0].keys())
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields2, lineterminator="\n")
        writer.writeheader()
        writer.writerows(bucket_rows)

    total_skips = sum(as_int(r["prealign_skip_shared_mmap_strict"]) + as_int(r["prealign_skip_shared_mmap_chain"]) for r in rows)
    max_overflow = max((as_int(r["shared_mmap_overflow_count"]) for r in rows), default=0)
    summary = {
        "chrom": args.chrom,
        "d_values": len(rows),
        "output_root": str(args.output_root),
        "per_d_timing_tsv": str(out_tsv),
        "bucket_summary_tsv": str(bucket_tsv),
        "total_scanner_runtime_seconds": total_runtime,
        "total_alignin_calls": sum(as_int(r["ALIGNIN_calls"]) for r in rows),
        "total_alignout_calls": sum(as_int(r["ALIGNOUT_calls"]) for r in rows),
        "total_shared_mmap_skips": total_skips,
        "max_shared_mmap_overflow_count": max_overflow,
        "post_alignout_compact_filter_seconds": post_filter_seconds,
        "post_alignout_contained_filtered_final_count": post_filter_reports,
        "shared_cache_expected": True,
        "all_runs_attached_shared_mmap": all(as_int(r["shared_mmap_attached"]) == 1 for r in rows) if rows else False,
    }
    (args.output_root / "dense_parallel_runtime_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
