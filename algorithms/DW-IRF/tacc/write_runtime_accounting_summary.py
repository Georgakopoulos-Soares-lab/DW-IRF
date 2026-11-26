#!/usr/bin/env python3
"""Write corrected DW-IRF runtime accounting from per-D run metadata."""
from __future__ import annotations

import argparse
import json
import statistics as st
from pathlib import Path


def read_count(path: Path) -> int:
    return sum(1 for line in path.read_text().splitlines() if line.strip())


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs-root", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--d-values-step2000", required=True, type=Path)
    ap.add_argument("--d-values-step2400", required=True, type=Path)
    ap.add_argument("--sample-d-values", required=True, type=Path)
    ap.add_argument("--per-node-parallelism", required=True, type=int)
    ap.add_argument("--max-concurrent-batches", type=int, default=4)
    ap.add_argument("--label", default="calibration")
    args = ap.parse_args()

    rows: list[float] = []
    failed: list[tuple[str, object]] = []
    for path in sorted(args.runs_root.glob("D*_W1200/run_metadata.json")):
        meta = json.loads(path.read_text())
        rc = meta.get("exit_code", meta.get("returncode"))
        if rc == 0 and meta.get("runtime_seconds") is not None:
            rows.append(float(meta["runtime_seconds"]))
        else:
            failed.append((path.parent.name, rc))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    n2000 = read_count(args.d_values_step2000)
    n2400 = read_count(args.d_values_step2400)
    nsamp = read_count(args.sample_d_values)
    out = args.out_dir / "runtime_calibration_summary.tsv"
    md = args.out_dir / "runtime_calibration_summary.md"

    if not rows:
        out.write_text(f"metric\tvalue\nnum_successful_runs\t0\nnum_failed_runs\t{len(failed)}\n")
        md.write_text("# Runtime Calibration\n\nNo successful runs.\n")
        return 1

    vals = sorted(rows)

    def pct(q: float) -> float:
        return vals[round((len(vals) - 1) * q)]

    def serial(n: int, sec: float) -> float:
        return n * sec / 3600.0

    def billed(n: int, sec: float) -> float:
        return serial(n, sec) / args.per_node_parallelism

    def wall(n: int, sec: float) -> float:
        return billed(n, sec) / args.max_concurrent_batches

    mean = st.mean(rows)
    median = st.median(rows)
    p90 = pct(0.90)
    p99 = pct(0.99)
    max_runtime = max(rows)

    lines: list[tuple[str, object]] = [
        ("label", args.label),
        ("num_sampled_d_values_requested", nsamp),
        ("num_successful_runs", len(rows)),
        ("num_failed_runs", len(failed)),
        ("per_node_parallelism", args.per_node_parallelism),
        ("num_concurrent_nodes", args.max_concurrent_batches),
        ("num_total_d_values_step2000", n2000),
        ("num_total_d_values_step2400", n2400),
        ("runtime_per_D_sec_mean", mean),
        ("runtime_per_D_sec_median", median),
        ("runtime_per_D_sec_p90", p90),
        ("runtime_per_D_sec_p99", p99),
        ("runtime_per_D_sec_max", max_runtime),
    ]
    for step, n_values in [("step2000", n2000), ("step2400", n2400)]:
        for name, seconds in [("mean", mean), ("p90", p90), ("p99", p99)]:
            lines.append((f"{step}_serial_process_hours_{name}", serial(n_values, seconds)))
            lines.append((f"{step}_estimated_billed_node_hours_{name}", billed(n_values, seconds)))
            lines.append((f"{step}_estimated_walltime_hours_{name}", wall(n_values, seconds)))
    if failed:
        lines.append(("failed_run_dirs", ";".join(f"{name}:{rc}" for name, rc in failed[:50])))

    out.write_text("metric\tvalue\n" + "".join(f"{key}\t{value}\n" for key, value in lines))
    md.write_text(
        f"# DW-IRF Runtime Calibration: {args.label}\n\n"
        "Definitions:\n\n"
        "- serial_process_hours = num_d_values * runtime_per_D_sec / 3600\n"
        "- estimated_billed_node_hours = serial_process_hours / RUN_PARALLELISM\n"
        "- estimated_walltime_hours = estimated_billed_node_hours / MAX_CONCURRENT_BATCHES\n\n"
        "Settings:\n\n"
        f"- RUN_PARALLELISM: {args.per_node_parallelism}\n"
        "- CPUS_PER_TASK: 56\n"
        f"- MAX_CONCURRENT_BATCHES assumed: {args.max_concurrent_batches}\n"
        f"- successful sampled D-runs: {len(rows)}\n"
        f"- failed sampled D-runs: {len(failed)}\n"
        f"- mean runtime per D: {mean:.3f} sec\n"
        f"- median runtime per D: {median:.3f} sec\n"
        f"- p90 runtime per D: {p90:.3f} sec\n"
        f"- p99 runtime per D: {p99:.3f} sec\n\n"
        "D_STEP=2000:\n\n"
        f"- D values: {n2000}\n"
        f"- serial process-hours, mean: {serial(n2000, mean):.2f}\n"
        f"- billed node-hours, mean: {billed(n2000, mean):.2f}\n"
        f"- walltime hours with {args.max_concurrent_batches} nodes, mean: {wall(n2000, mean):.2f}\n"
        f"- serial process-hours, p90: {serial(n2000, p90):.2f}\n"
        f"- billed node-hours, p90: {billed(n2000, p90):.2f}\n"
        f"- walltime hours with {args.max_concurrent_batches} nodes, p90: {wall(n2000, p90):.2f}\n\n"
        "D_STEP=2400:\n\n"
        f"- D values: {n2400}\n"
        f"- serial process-hours, mean: {serial(n2400, mean):.2f}\n"
        f"- billed node-hours, mean: {billed(n2400, mean):.2f}\n"
        f"- walltime hours with {args.max_concurrent_batches} nodes, mean: {wall(n2400, mean):.2f}\n"
        f"- serial process-hours, p90: {serial(n2400, p90):.2f}\n"
        f"- billed node-hours, p90: {billed(n2400, p90):.2f}\n"
        f"- walltime hours with {args.max_concurrent_batches} nodes, p90: {wall(n2400, p90):.2f}\n"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
