#!/usr/bin/env python3
"""Run a small DW-IRF profiling grid and summarize runtime bottleneck counters."""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path


DEFAULT_D_VALUES = [10_000, 100_000, 1_000_000, 2_000_000]
PROFILE_KEYS = [
    "tuple_matches_visited",
    "tuple_matches_accepted_after_DW_check",
    "add_tuple_match_to_Center3_calls",
    "intervalmatches3_calls",
    "TestIntervalCriteria34_calls",
    "TestIntervalCriteria34_passes",
    "centers_passing_interval_tests",
    "centerseen_hits",
    "centerseen_misses",
    "ALIGNIN_narrowbandwrap_calls",
    "ALIGNOUT_narrowbandwrap_calls",
    "ALIGNOUT_candidates_before_suppression",
    "ALIGNOUT_calls_after_suppression",
    "ALIGNOUT_suppressed_nearby",
    "outputs_after_suppression",
    "rejected_center_cache_skips",
    "raw_outputs_before_min_report_arm",
    "final_outputs_after_min_report_arm",
    "outputs_suppressed_min_report_arm",
    "ALIGNIN_successes",
    "ALIGNOUT_successes",
    "ALIGNOUT_mean_time_seconds",
    "ALIGNOUT_p50_time_seconds",
    "ALIGNOUT_p90_time_seconds",
    "ALIGNOUT_p99_time_seconds",
    "ALIGNOUT_max_time_seconds",
    "reported_arm_length_p50",
    "reported_arm_length_p90",
    "reported_arm_length_p99",
    "reported_arm_length_max",
    "reported_spacer_length_p50",
    "reported_spacer_length_p90",
    "reported_spacer_length_p99",
    "reported_spacer_length_max",
    "final_score_p50",
    "final_score_p90",
    "final_score_p99",
    "final_score_max",
    "compare_alignin_samples",
    "compare_alignin_capped_passes",
    "compare_alignin_full_passes",
    "ALIGNIN_Classlength_max_before_cap",
    "ALIGNIN_Classlength_max_after_cap",
    "ALIGNOUT_Classlength_max_before_cap",
    "ALIGNOUT_Classlength_max_after_cap",
    "wall_seed_scan_inclusive_seconds",
    "wall_seed_scan_other_exclusive_seconds",
    "wall_intervalmatches3_seconds",
    "wall_TestIntervalCriteria34_seconds",
    "wall_interval_tests_seconds",
    "wall_centerseen_seconds",
    "wall_rejected_cache_lookup_seconds",
    "wall_support_filter_seconds",
    "wall_ALIGNIN_seconds",
    "wall_ALIGNOUT_seconds",
    "wall_output_seconds",
]


def scratch_default_out_dir() -> Path:
    scratch = os.environ.get("DW_IRF_SCRATCH_ROOT")
    if not scratch:
        scratch_base = os.environ.get("SCRATCH")
        if not scratch_base:
            raise SystemExit("SCRATCH is unset; pass --out-dir under scratch or set DW_IRF_SCRATCH_ROOT")
        scratch = str(Path(scratch_base) / "repeat_finder")
    group = os.environ.get("DW_IRF_RUN_GROUP", "dwirf_profile_runtime_d_grid")
    return Path(scratch) / group / "dw_irf_runtime_profile_d_grid"


def assert_not_work(path: Path, label: str) -> None:
    real = path.expanduser().resolve()
    if str(real).startswith("/work/"):
        raise SystemExit(f"{label} must not be under /work: {real}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compare DW-IRF runtime/profile counters across a small D grid.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--fasta", default="data/t2t_hs1/chrY.hs1.fa", help="Input FASTA.")
    parser.add_argument("--out-dir", default=None, help="Output directory. Defaults under $SCRATCH/repeat_finder.")
    parser.add_argument("--D", nargs="*", type=int, default=DEFAULT_D_VALUES, help="D values to run.")
    parser.add_argument("--W", type=int, default=1200, help="DW half-window.")
    parser.add_argument("--interval-size", type=int, default=1200, help="IRF interval size.")
    parser.add_argument("--tuple-index", type=int, default=3, choices=(0, 1, 2, 3), help="Tuple stream.")
    parser.add_argument("--cap-inward", "--cap-inward-alignment", dest="cap_inward_alignment", action="store_true",
                        help="Enable DW_IRF_CAP_INWARD_ALIGNMENT=1.")
    parser.add_argument("--alignment-cap-extra", type=int, default=100, help="DW_IRF_ALIGNMENT_CAP_EXTRA.")
    parser.add_argument("--min-report-arm", type=int, default=0, help="DW_IRF_MIN_REPORT_ARM.")
    parser.add_argument("--timeout-seconds", type=float, default=None, help="Per-run timeout.")
    parser.add_argument("--no-build", action="store_true", help="Skip runner build step.")
    return parser.parse_args()


def parse_profile(stderr_text: str) -> dict[str, str]:
    profile: dict[str, str] = {}
    for line in stderr_text.splitlines():
        match = re.match(r"\s*([A-Za-z0-9_]+)\s*=\s*(.+?)\s*$", line)
        if match:
            profile[match.group(1)] = match.group(2)
    return profile


def count_output_rows(stdout_path: Path) -> int:
    if not stdout_path.exists():
        return 0
    count = 0
    with stdout_path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("@"):
                continue
            first = line.split(maxsplit=1)[0]
            if first.lstrip("-").isdigit():
                count += 1
    return count


def run_one(args: argparse.Namespace, runner: Path, fasta: Path, out_dir: Path, d_value: int) -> dict[str, str]:
    run_dir = out_dir / "dw_irf_runs" / f"D{d_value}_W{args.W}"
    run_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    if args.cap_inward_alignment:
        env["DW_IRF_CAP_INWARD_ALIGNMENT"] = "1"
    env["DW_IRF_ALIGNMENT_CAP_EXTRA"] = str(args.alignment_cap_extra)
    env["DW_IRF_MIN_REPORT_ARM"] = str(args.min_report_arm)
    command = [
        sys.executable,
        str(runner),
        "--fasta",
        str(fasta),
        "--D",
        str(d_value),
        "--W",
        str(args.W),
        "--interval-size",
        str(args.interval_size),
        "--tuple-index",
        str(args.tuple_index),
        "--out-dir",
        str(run_dir),
    ]
    if args.no_build:
        command.append("--no-build")
    if args.timeout_seconds is not None:
        command.extend(["--timeout-seconds", str(args.timeout_seconds)])
    completed = subprocess.run(command, env=env, check=False)
    stderr_text = (run_dir / "dw_irf.stderr.txt").read_text(errors="replace") if (run_dir / "dw_irf.stderr.txt").exists() else ""
    profile = parse_profile(stderr_text)
    metadata_path = run_dir / "dw_irf_metadata.json"
    metadata = json.loads(metadata_path.read_text()) if metadata_path.exists() else {}
    row: dict[str, str] = {
        "D": str(d_value),
        "W": str(args.W),
        "interval_size": str(args.interval_size),
        "tuple_index": str(args.tuple_index),
        "cap_inward_alignment": "1" if args.cap_inward_alignment else "0",
        "alignment_cap_extra": str(args.alignment_cap_extra),
        "min_report_arm": str(args.min_report_arm),
        "returncode": str(completed.returncode),
        "runtime_seconds": str(metadata.get("runtime_seconds", "")),
        "output_count": str(count_output_rows(run_dir / "dw_irf.stdout.txt")),
        "run_dir": str(run_dir),
    }
    for key in PROFILE_KEYS:
        row[key] = profile.get(key, "")
    return row


def main() -> int:
    args = parse_args()
    repo_root = Path(__file__).resolve().parents[2]
    runner = Path(__file__).resolve().parent / "run_dw_irf.py"
    fasta = Path(args.fasta)
    if not fasta.is_absolute():
        fasta = repo_root / fasta
    out_dir = Path(args.out_dir) if args.out_dir else scratch_default_out_dir()
    if not out_dir.is_absolute():
        out_dir = repo_root / out_dir
    assert_not_work(out_dir, "out_dir")
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = [run_one(args, runner, fasta, out_dir, d_value) for d_value in args.D]
    summary_path = out_dir / "dw_irf_runtime_profile_summary.tsv"
    fieldnames = list(rows[0].keys()) if rows else []
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {summary_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
