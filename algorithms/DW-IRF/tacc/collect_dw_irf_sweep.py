#!/usr/bin/env python3
"""Parse, collect, filter, and summarize DW-IRF D-sweep outputs."""
from __future__ import annotations

import argparse
import csv
import json
import statistics as stats
import sys
from pathlib import Path
from typing import Any

from contained_filter_ir_calls import read_calls, contained_filter, write_kept, write_removed

CALL_FIELDS = [
    "raw_call_id", "D", "W", "interval_size", "chrom", "left_start", "left_end",
    "right_start", "right_end", "arm_len_left", "arm_len_right", "min_arm_len",
    "mean_arm_len", "spacer_len", "identity", "indel_pct", "score", "orientation",
    "source_run", "source_line_id",
]

csv.field_size_limit(sys.maxsize)


def parse_stdout(stdout: Path, out: Path, d: int, w: int, interval_size: int, chrom: str = "chrY") -> int:
    out.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with stdout.open(errors="replace") as inp, out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=CALL_FIELDS, lineterminator="\n")
        writer.writeheader()
        for line_id, line in enumerate(inp, start=1):
            raw = line.rstrip("\n")
            if not raw or raw.startswith("#"):
                continue
            parts = raw.split()
            if len(parts) < 10:
                continue
            try:
                left_start = int(float(parts[0]))
                left_end = int(float(parts[1]))
                left_len = int(float(parts[2]))
                right_start = int(float(parts[3]))
                right_end = int(float(parts[4]))
                right_len = int(float(parts[5]))
                spacer = int(float(parts[6]))
                identity = float(parts[7])
                indel_pct = float(parts[8])
                score = float(parts[9])
            except ValueError:
                continue
            count += 1
            raw_call_id = f"D{d}_LINE{line_id}"
            min_arm = min(left_len, right_len)
            mean_arm = (left_len + right_len) / 2.0
            writer.writerow({
                "raw_call_id": raw_call_id,
                "D": d,
                "W": w,
                "interval_size": interval_size,
                "chrom": chrom,
                "left_start": left_start,
                "left_end": left_end,
                "right_start": right_start,
                "right_end": right_end,
                "arm_len_left": left_len,
                "arm_len_right": right_len,
                "min_arm_len": min_arm,
                "mean_arm_len": f"{mean_arm:.3f}",
                "spacer_len": spacer,
                "identity": identity,
                "indel_pct": indel_pct,
                "score": score,
                "orientation": "+/-",
                "source_run": stdout.parent.name,
                "source_line_id": line_id,
            })
    return count


def load_json(path: Path) -> dict[str, Any]:
    try:
        return json.loads(path.read_text())
    except Exception:
        return {}


def run_dirs(runs_root: Path) -> list[Path]:
    return sorted([p for p in runs_root.iterdir() if p.is_dir() and p.name.startswith("D")]) if runs_root.exists() else []


def combine_parsed(runs_root: Path, out: Path) -> int:
    out.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=CALL_FIELDS, lineterminator="\n")
        writer.writeheader()
        for rd in run_dirs(runs_root):
            parsed = rd / "parsed_calls.tsv"
            if not parsed.exists():
                continue
            with parsed.open(newline="") as inp:
                reader = csv.DictReader(inp, delimiter="\t")
                for row in reader:
                    writer.writerow({field: row.get(field, "") for field in CALL_FIELDS})
                    count += 1
    return count


def filter_min_arm(in_path: Path, out_path: Path, min_arm: int) -> int:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with in_path.open(newline="") as inp, out_path.open("w", newline="") as out:
        reader = csv.DictReader(inp, delimiter="\t")
        writer = csv.DictWriter(out, delimiter="\t", fieldnames=reader.fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in reader:
            try:
                if int(float(row.get("min_arm_len", "0"))) >= min_arm:
                    writer.writerow(row)
                    count += 1
            except ValueError:
                pass
    return count


def bin_counts(values: list[int], bins: list[tuple[str, int | None, int | None]]) -> dict[str, int]:
    out = {}
    for label, lo, hi in bins:
        out[label] = sum((lo is None or v >= lo) and (hi is None or v < hi) for v in values)
    return out


def write_summary(results_dir: Path, runs_root: Path, d_values: Path | None, min_arm: int) -> None:
    all_raw = results_dir / "tables" / "all_raw_calls.tsv"
    arm1k = results_dir / "tables" / "all_arm1k_calls.tsv"
    final = results_dir / "tables" / "all_arm1k_contained_filtered.tsv"
    removed = results_dir / "tables" / "contained_removed_calls.tsv"
    successful = failed = 0
    runtimes: list[float] = []
    for rd in run_dirs(runs_root):
        meta = load_json(rd / "run_metadata.json") or load_json(rd / "dw_irf_metadata.json")
        rc = meta.get("exit_code", meta.get("returncode"))
        if rc == 0:
            successful += 1
        else:
            failed += 1
        if meta.get("runtime_seconds") is not None:
            try:
                runtimes.append(float(meta["runtime_seconds"]))
            except Exception:
                pass
    d_count = None
    if d_values and d_values.exists():
        d_count = sum(1 for line in d_values.read_text().splitlines() if line.strip())
    final_rows = []
    if final.exists():
        with final.open(newline="") as handle:
            final_rows = list(csv.DictReader(handle, delimiter="\t"))
    arm_values = [int(float(r.get("min_arm_len", 0))) for r in final_rows]
    spacer_values = [int(float(r.get("spacer_len", 0))) for r in final_rows]
    raw_count = max(0, sum(1 for _ in all_raw.open()) - 1) if all_raw.exists() else 0
    arm_count = max(0, sum(1 for _ in arm1k.open()) - 1) if arm1k.exists() else 0
    removed_count = max(0, sum(1 for _ in removed.open()) - 1) if removed.exists() else 0
    summary = {
        "d_values": d_count,
        "successful_runs": successful,
        "failed_runs": failed,
        "total_runtime_seconds_summed_across_D_runs": sum(runtimes),
        "mean_runtime_seconds_per_D": stats.mean(runtimes) if runtimes else None,
        "raw_call_count": raw_count,
        f"arm_ge_{min_arm}_raw_call_count": arm_count,
        "contained_filter_final_count": len(final_rows),
        "number_removed_by_containment": removed_count,
        "arm_length_bins": bin_counts(arm_values, [("1k-5k", 1000, 5000), ("5k-10k", 5000, 10000), ("10k-50k", 10000, 50000), ("50k-100k", 50000, 100000), (">=100k", 100000, None)]),
        "spacer_bins": bin_counts(spacer_values, [("<10k", None, 10000), ("10k-100k", 10000, 100000), ("100k-1M", 100000, 1000000), ("1M-5M", 1000000, 5000000), (">=5M", 5000000, None)]),
    }
    (results_dir / "sweep_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    md = ["# DW-IRF D Sweep Summary", "", "Final redundancy handling: contained-call removal only. No overlap-union IRs are created.", ""]
    for key, value in summary.items():
        md.append(f"- {key}: {value}")
    (results_dir / "sweep_summary.md").write_text("\n".join(md) + "\n")


def write_runtime_calibration_summary(
    results_dir: Path,
    runs_root: Path,
    d_values: Path,
    full_d_values: Path | None,
    per_node_parallelism: int,
    max_concurrent_nodes: int,
) -> None:
    rows = []
    for rd in run_dirs(runs_root):
        meta = load_json(rd / "run_metadata.json") or load_json(rd / "dw_irf_metadata.json")
        if meta.get("runtime_seconds") is not None and meta.get("exit_code", meta.get("returncode", 1)) == 0:
            rows.append(float(meta["runtime_seconds"]))
    if not rows:
        return
    total_d = sum(1 for line in full_d_values.read_text().splitlines() if line.strip()) if full_d_values and full_d_values.exists() else None
    sampled = sum(1 for line in d_values.read_text().splitlines() if line.strip())
    def pct(vals: list[float], q: float) -> float:
        vals = sorted(vals)
        idx = min(len(vals) - 1, max(0, round((len(vals) - 1) * q)))
        return vals[idx]
    mean = stats.mean(rows)
    median = stats.median(rows)
    p90 = pct(rows, 0.90)
    p99 = pct(rows, 0.99)
    maxv = max(rows)
    table = results_dir / "runtime_calibration_summary.tsv"
    total_for_est = total_d or sampled
    alt_2400 = None
    if full_d_values and full_d_values.exists():
        candidate = full_d_values.with_name("d_values_step2400.txt")
        if candidate.exists():
            alt_2400 = sum(1 for line in candidate.read_text().splitlines() if line.strip())
    def serial_process_hours(n_values: int, rt: float) -> float:
        return n_values * rt / 3600.0

    def billed_node_hours(n_values: int, rt: float) -> float:
        return serial_process_hours(n_values, rt) / per_node_parallelism

    def walltime_hours(n_values: int, rt: float) -> float:
        return billed_node_hours(n_values, rt) / max_concurrent_nodes

    metric_rows = [
        ("num_total_d_values", total_d if total_d is not None else "NA"),
        ("num_sampled_d_values", sampled),
        ("mean_runtime_per_D_sec", mean),
        ("median_runtime_per_D_sec", median),
        ("p90_runtime_per_D_sec", p90),
        ("p99_runtime_per_D_sec", p99),
        ("max_runtime_per_D_sec", maxv),
        ("per_node_parallelism", per_node_parallelism),
        ("num_concurrent_nodes", max_concurrent_nodes),
    ]
    for label, n_values in [("step2000", total_for_est), ("step2400", alt_2400)]:
        if n_values is None:
            metric_rows.extend([
                (f"{label}_num_d_values", "NA"),
                (f"{label}_serial_process_hours_mean", "NA"),
                (f"{label}_estimated_billed_node_hours_mean", "NA"),
                (f"{label}_estimated_walltime_hours_mean", "NA"),
                (f"{label}_serial_process_hours_p90", "NA"),
                (f"{label}_estimated_billed_node_hours_p90", "NA"),
                (f"{label}_estimated_walltime_hours_p90", "NA"),
            ])
            continue
        metric_rows.extend([
            (f"{label}_num_d_values", n_values),
            (f"{label}_serial_process_hours_mean", serial_process_hours(n_values, mean)),
            (f"{label}_estimated_billed_node_hours_mean", billed_node_hours(n_values, mean)),
            (f"{label}_estimated_walltime_hours_mean", walltime_hours(n_values, mean)),
            (f"{label}_serial_process_hours_p90", serial_process_hours(n_values, p90)),
            (f"{label}_estimated_billed_node_hours_p90", billed_node_hours(n_values, p90)),
            (f"{label}_estimated_walltime_hours_p90", walltime_hours(n_values, p90)),
            (f"{label}_serial_process_hours_p99", serial_process_hours(n_values, p99)),
            (f"{label}_estimated_billed_node_hours_p99", billed_node_hours(n_values, p99)),
            (f"{label}_estimated_walltime_hours_p99", walltime_hours(n_values, p99)),
        ])
    with table.open("w") as out:
        out.write("metric\tvalue\n")
        for key, val in metric_rows:
            out.write(f"{key}\t{val}\n")
    md = results_dir / "runtime_calibration_summary.md"
    md.write_text(
        "# DW-IRF Runtime Calibration\n\n"
        "This is an estimate. Full sweep should not be submitted until the user confirms.\n\n"
        f"- sampled D values: {sampled}\n"
        f"- total D values estimated: {total_d if total_d is not None else 'NA'}\n"
        f"- mean runtime per D: {mean:.3f} sec\n"
        f"- p90 runtime per D: {p90:.3f} sec\n"
        f"- per-node parallelism: {per_node_parallelism}\n"
        f"- concurrent nodes assumed: {max_concurrent_nodes}\n"
        f"- D step 2000 runs: {total_for_est}\n"
        f"- D step 2000 serial process-hours, mean: {serial_process_hours(total_for_est, mean):.3f}\n"
        f"- D step 2000 billed node-hours, mean: {billed_node_hours(total_for_est, mean):.3f}\n"
        f"- D step 2000 walltime hours, mean: {walltime_hours(total_for_est, mean):.3f}\n"
        f"- D step 2000 serial process-hours, p90: {serial_process_hours(total_for_est, p90):.3f}\n"
        f"- D step 2000 billed node-hours, p90: {billed_node_hours(total_for_est, p90):.3f}\n"
        f"- D step 2000 walltime hours, p90: {walltime_hours(total_for_est, p90):.3f}\n"
        f"- D step 2400 runs: {alt_2400 if alt_2400 is not None else 'NA'}\n"
    )


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parse-run", type=Path, help="Parse one run directory stdout into parsed_calls.tsv")
    p.add_argument("--D", type=int, default=None)
    p.add_argument("--W", type=int, default=1200)
    p.add_argument("--interval-size", type=int, default=1200)
    p.add_argument("--chrom", default="chrY")
    p.add_argument("--out", type=Path, default=None)
    p.add_argument("--runs-root", type=Path, default=None)
    p.add_argument("--results-dir", type=Path, default=None)
    p.add_argument("--d-values", type=Path, default=None)
    p.add_argument("--min-arm-len", type=int, default=1000)
    p.add_argument("--containment-tolerance-bp", type=int, default=0)
    p.add_argument("--runtime-calibration", action="store_true")
    p.add_argument("--full-d-values", type=Path, default=None)
    p.add_argument("--cores-per-node", type=int, default=1)
    p.add_argument("--max-concurrent-batches", type=int, default=4)
    p.add_argument("--summary-only", action="store_true",
                   help="Only write runtime calibration summary from run metadata; do not recombine/filter calls.")
    args = p.parse_args()

    if args.parse_run:
        if args.D is None:
            meta = load_json(args.parse_run / "dw_irf_metadata.json")
            args.D = int(meta.get("D", -1))
        if args.D is None or args.D < 0:
            raise SystemExit("--D is required when parse-run metadata is missing")
        stdout = args.parse_run / "dw_irf.stdout.txt"
        out = args.out or (args.parse_run / "parsed_calls.tsv")
        count = parse_stdout(stdout, out, args.D, args.W, args.interval_size, args.chrom)
        (args.parse_run / "parsed_call_count.txt").write_text(f"{count}\n")
        print(f"parsed_calls\t{count}")
        return 0

    if not args.runs_root or not args.results_dir:
        raise SystemExit("Provide either --parse-run or both --runs-root and --results-dir")
    if args.summary_only:
        if not args.runtime_calibration:
            raise SystemExit("--summary-only currently requires --runtime-calibration")
        write_runtime_calibration_summary(
            args.results_dir,
            args.runs_root,
            args.d_values or Path(""),
            args.full_d_values,
            args.cores_per_node,
            args.max_concurrent_batches,
        )
        return 0
    tables = args.results_dir / "tables"
    raw = tables / "all_raw_calls.tsv"
    arm = tables / "all_arm1k_calls.tsv"
    kept = tables / "all_arm1k_contained_filtered.tsv"
    removed = tables / "contained_removed_calls.tsv"
    raw_count = combine_parsed(args.runs_root, raw)
    arm_count = filter_min_arm(raw, arm, args.min_arm_len)
    fieldnames, calls = read_calls(arm)
    kept_calls, removed_calls = contained_filter(calls, args.containment_tolerance_bp)
    write_kept(kept, fieldnames, kept_calls)
    write_removed(removed, fieldnames, removed_calls)
    write_summary(args.results_dir, args.runs_root, args.d_values, args.min_arm_len)
    if args.runtime_calibration:
        write_runtime_calibration_summary(
            args.results_dir,
            args.runs_root,
            args.d_values or Path(""),
            args.full_d_values,
            args.cores_per_node,
            args.max_concurrent_batches,
        )
    print(f"raw_calls\t{raw_count}")
    print(f"arm_ge_{args.min_arm_len}_calls\t{arm_count}")
    print(f"contained_filtered_calls\t{len(kept_calls)}")
    print(f"contained_removed_calls\t{len(removed_calls)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
