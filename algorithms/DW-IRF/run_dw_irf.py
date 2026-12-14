#!/usr/bin/env python3
# Archit Patil's original DW-IRF contributions: AGPL-3.0-or-later.
# See docs/licensing.md for scope and attribution.
"""Run the self-contained Distance-Windowed IRF implementation.

This wrapper does not call or patch tools/IRF-src. It builds and runs only
algorithms/DW-IRF/full_source/dw_irf.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shlex
import subprocess
import sys
import time
from pathlib import Path

DEFAULT_INTERVAL_SIZE = 1200
DEFAULT_TUPLE_INDEX = 3
C_INT_MAX = 2**31 - 1
DEFAULT_IRF_ARGS = [
    "2", "7", "7", "80", "10", "50",
    "-d", "-h", "-ngs", "-r0",
]
TUPLE_MEANING = {0: "all", 1: "t4", 2: "t5", 3: "t7"}


def truthy(value: str | None) -> bool:
    return str(value or "0").lower() in {"1", "true", "yes", "on"}


def assert_scratch_path(path: Path, label: str) -> None:
    real = path.resolve()
    if str(real).startswith("/work/"):
        raise SystemExit(f"error: {label} must not be under /work when DW_IRF_ENFORCE_SCRATCH_PATHS=1: {real}")
    allowed = []
    for key in ("DW_IRF_SCRATCH_ROOT", "SCRATCH", "TMPDIR"):
        value = os.environ.get(key)
        if value:
            allowed.append(Path(value).expanduser().resolve())
    if str(real).startswith(("/scratch/", "/tmp/", "/var/tmp/", "/private/tmp/")):
        return
    if any(real == root or root in real.parents for root in allowed):
        return
    raise SystemExit(f"error: {label} must be under scratch/TMPDIR when DW_IRF_ENFORCE_SCRATCH_PATHS=1: {real}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run self-contained Distance-Windowed IRF (DW-IRF).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--fasta", required=True, help="Input FASTA path.")
    parser.add_argument("--D", required=True, type=int, help="Expected tuple displacement, approximately arm + spacer.")
    parser.add_argument("--W", type=int, default=None, help="Distance half-window. Defaults to --interval-size when omitted.")
    parser.add_argument("--interval-size", type=int, default=DEFAULT_INTERVAL_SIZE, help="Local IRF evidence interval size.")
    parser.add_argument("--tuple-index", type=int, choices=(0, 1, 2, 3), default=DEFAULT_TUPLE_INDEX,
                        help="Tuple stream to process: 0=all, 1=t4, 2=t5, 3=t7.")
    parser.add_argument("--out-dir", required=True, help="Output directory.")
    parser.add_argument("--debug-history", action="store_true", help="Print defensive stale-match diagnostics.")
    parser.add_argument("--center-only", action="store_true",
                        help="Stop after IRF interval-center gate, write passed centers, and skip narrowband alignment.")
    parser.add_argument("--no-build", action="store_true", help="Skip rebuilding dw_irf before running.")
    parser.add_argument("--timeout-seconds", type=float, default=None,
                        help="Optional wall-clock timeout for the DW-IRF executable.")
    parser.add_argument("--shared-ir-cache", choices=("none", "shared"), default="none",
                        help="Enable the two-level IR cache; attach to mmap when --shared-ir-cache-mmap-path is set.")
    parser.add_argument("--shared-ir-cache-mmap-path",
                        help="File-backed shared-memory cache path shared by multiple DW-IRF processes.")
    parser.add_argument("--shared-ir-cache-mmap-capacity", type=int,
                        help="Maximum shared cache records for the mmap backing store.")
    parser.add_argument("--shared-ir-cache-mmap-center-bin-size", type=int,
                        help="Center-bin size used by the shared mmap index.")
    parser.add_argument("--no-shared-ir-cache-audit-logs", action="store_true",
                        help="Disable verbose shared-cache skip/publication TSVs; keep compact stats TSV.")
    parser.add_argument("irf_args", nargs=argparse.REMAINDER,
                        help="Optional raw IRF arguments after --. Defaults to the standard DW-IRF args.")
    args = parser.parse_args()
    if args.D < 0:
        parser.error("--D must be non-negative")
    if args.interval_size <= 0:
        parser.error("--interval-size must be positive")
    if args.W is None:
        args.W = args.interval_size
    if args.W < 0:
        parser.error("--W must be non-negative")
    if not 1 <= args.D + args.W <= C_INT_MAX:
        parser.error("--D + --W must be between 1 and 2147483647")
    if args.interval_size > C_INT_MAX:
        parser.error("--interval-size exceeds 2147483647")
    if args.timeout_seconds is not None and (
        not math.isfinite(args.timeout_seconds) or args.timeout_seconds <= 0
    ):
        parser.error("--timeout-seconds must be finite and positive")
    for option in ("shared_ir_cache_mmap_capacity", "shared_ir_cache_mmap_center_bin_size"):
        value = getattr(args, option)
        if value is not None and value <= 0:
            parser.error(f"--{option.replace('_', '-')} must be positive")
    if args.irf_args and args.irf_args[0] == "--":
        args.irf_args = args.irf_args[1:]
    if not args.irf_args:
        args.irf_args = DEFAULT_IRF_ARGS[:]
    return args


def main() -> int:
    args = parse_args()
    script_dir = Path(__file__).resolve().parent
    src_dir = script_dir / "full_source"
    binary = src_dir / "dw_irf"
    fasta = Path(args.fasta).expanduser().resolve()
    out_dir = Path(args.out_dir).expanduser().resolve()
    if truthy(os.environ.get("DW_IRF_ENFORCE_SCRATCH_PATHS")):
        assert_scratch_path(out_dir, "out-dir")
        if args.shared_ir_cache_mmap_path:
            assert_scratch_path(Path(args.shared_ir_cache_mmap_path), "shared mmap path")

    if not fasta.is_file():
        print(f"error: FASTA is not a readable file: {fasta}", file=sys.stderr)
        return 2
    try:
        with fasta.open("rb") as handle:
            handle.read(1)
        out_dir.mkdir(parents=True, exist_ok=True)
        if not args.no_build:
            subprocess.run(["make", "-C", str(src_dir), "dw_irf"], check=True)
        if not os.access(binary, os.X_OK):
            print(f"error: DW-IRF binary unavailable; run make -C {src_dir}", file=sys.stderr)
            return 2
    except (OSError, subprocess.CalledProcessError) as exc:
        print(f"error: could not prepare DW-IRF run: {exc}", file=sys.stderr)
        return 2

    env = os.environ.copy()
    env.update({
        "DW_IRF_D": str(args.D),
        "DW_IRF_W": str(args.W),
        "DW_IRF_INTERVAL_SIZE": str(args.interval_size),
        "DW_IRF_TUPLE_INDEX": str(args.tuple_index),
        "DW_IRF_DEBUG_HISTORY": "1" if args.debug_history else "0",
        "DW_IRF_CENTER_ONLY": "1" if args.center_only else "0",
        "DW_IRF_CENTER_CSV": str(out_dir / "dw_irf_passed_centers.csv"),
        "DW_IRF_ALIGNOUT_TSV": str(out_dir / f"dw_irf_alignout_calls_D{args.D}.tsv"),
        "DW_IRF_ALIGNIN_CANDIDATE_TSV": str(out_dir / "dw_irf_alignin_candidates.tsv"),
        "DW_IRF_ADAPTIVE_PREALIGN_SKIP_TSV": str(out_dir / "adaptive_prealign_chain_skips.tsv"),
        "DW_IRF_ADAPTIVE_CHAIN_STATS_TSV": str(out_dir / "adaptive_chain_stats.tsv"),
        "DW_IRF_SHARED_IR_CACHE_MODE": args.shared_ir_cache,
        "DW_IRF_SHARED_IR_CACHE_STATS_TSV": str(out_dir / "shared_ir_cache_stats.tsv"),
    })
    if args.timeout_seconds is not None:
        env["DW_IRF_RUNTIME_LIMIT_SECONDS"] = str(args.timeout_seconds)
    if not args.no_shared_ir_cache_audit_logs:
        env["DW_IRF_SHARED_IR_CACHE_SKIPS_TSV"] = str(out_dir / "shared_ir_cache_skips.tsv")
        env["DW_IRF_SHARED_IR_CACHE_PUBLICATIONS_TSV"] = str(out_dir / "shared_ir_cache_publications.tsv")
    if args.shared_ir_cache_mmap_path:
        env["DW_IRF_SHARED_IR_CACHE_MMAP_PATH"] = str(Path(args.shared_ir_cache_mmap_path).resolve())
    if args.shared_ir_cache_mmap_capacity:
        env["DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY"] = str(args.shared_ir_cache_mmap_capacity)
    if args.shared_ir_cache_mmap_center_bin_size:
        env["DW_IRF_SHARED_IR_CACHE_MMAP_CENTER_BIN_SIZE"] = str(args.shared_ir_cache_mmap_center_bin_size)
    command = [str(binary), str(fasta), *args.irf_args]
    started = time.time()
    stdout_path = out_dir / "dw_irf.stdout.txt"
    stderr_path = out_dir / "dw_irf.stderr.txt"
    error = None
    returncode = 0
    with stdout_path.open("w") as stdout, stderr_path.open("w") as stderr:
        try:
            completed = subprocess.run(
                command,
                cwd=out_dir,
                env=env,
                stdout=stdout,
                stderr=stderr,
                check=False,
                # The scanner observes the requested deadline at safe scan-loop
                # boundaries. This fallback catches a stuck alignment/cleanup.
                timeout=(args.timeout_seconds + 60.0) if args.timeout_seconds is not None else None,
            )
            returncode = completed.returncode
        except subprocess.TimeoutExpired as exc:
            error = f"TimeoutExpired after {args.timeout_seconds} seconds"
            returncode = 124
        except Exception as exc:  # pragma: no cover - defensive metadata path
            error = repr(exc)
            returncode = 1
    runtime = time.time() - started

    metadata = {
        "algorithm": "Distance-Windowed IRF",
        "short_name": "DW-IRF",
        "tuple_index": args.tuple_index,
        "tuple_index_meaning": TUPLE_MEANING[args.tuple_index],
        "D": args.D,
        "W": args.W,
        "interval_size": args.interval_size,
        "distance_window": [max(1, args.D - args.W), args.D + args.W],
        "distance_window_requested": [args.D - args.W, args.D + args.W],
        "distance_window_effective": [max(1, args.D - args.W), args.D + args.W],
        "history_mode": "lagged_window",
        "history_source": os.environ.get("DW_IRF_HISTORY_SOURCE", "lagged_window"),
        "full_history_map_dir": os.environ.get("DW_IRF_FULL_HISTORY_MAP_DIR", ""),
        "active_history_width": args.D + args.W - max(1, args.D - args.W) + 1,
        "old_history_mode": "0_to_D_plus_W",
        "fasta": str(fasta),
        "source_dir": str(src_dir),
        "irf_args": args.irf_args,
        "legacy_size_loop_filters": "disabled",
        "alignment_sequence_output": "disabled",
        "output_mode": "coordinates_and_metrics_only",
        "min_report_arm": os.environ.get("DW_IRF_MIN_REPORT_ARM", "0"),
        "post_alignout_containment": os.environ.get(
            "DW_IRF_POST_ALIGNOUT_CONTAINMENT",
            os.environ.get("DW_IRF_POST_ALIGNOUT_CONTAINMENT_SUPPRESSION", "1"),
        ),
        "cache_post_alignout_dup_rejections": os.environ.get("DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS", "0"),
        "post_alignout_dup_cache_radius": os.environ.get(
            "DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS",
            os.environ.get("DW_IRF_DUP_REJECTION_CACHE_RADIUS", "1200"),
        ),
        "dup_rejection_cache_radius_alias": os.environ.get("DW_IRF_DUP_REJECTION_CACHE_RADIUS", ""),
        "duplicate_criteria_mode": os.environ.get("DW_IRF_DUPLICATE_CRITERIA_MODE", "default"),
        "chain_filter_mode": os.environ.get(
            "DW_IRF_CHAIN_FILTER_MODE",
            "aggressive" if os.environ.get("DW_IRF_CHAIN_SIDE_THROTTLE", "0") not in ("", "0") else "legacy",
        ),
        "adaptive_prealign_chain_filter": os.environ.get("DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER", "0"),
        "adaptive_prealign_skip_tsv": str(out_dir / "adaptive_prealign_chain_skips.tsv"),
        "adaptive_chain_stats_tsv": str(out_dir / "adaptive_chain_stats.tsv"),
        "shared_ir_cache": args.shared_ir_cache,
        "shared_ir_cache_mmap_path": str(Path(args.shared_ir_cache_mmap_path).resolve()) if args.shared_ir_cache_mmap_path else "",
        "shared_ir_cache_mmap_capacity": args.shared_ir_cache_mmap_capacity,
        "shared_ir_cache_mmap_center_bin_size": args.shared_ir_cache_mmap_center_bin_size,
        "shared_ir_cache_audit_logs": not args.no_shared_ir_cache_audit_logs,
        "shared_ir_cache_skips_tsv": str(out_dir / "shared_ir_cache_skips.tsv") if not args.no_shared_ir_cache_audit_logs else "",
        "shared_ir_cache_publications_tsv": str(out_dir / "shared_ir_cache_publications.tsv") if not args.no_shared_ir_cache_audit_logs else "",
        "shared_ir_cache_stats_tsv": str(out_dir / "shared_ir_cache_stats.tsv"),
        "alignout_tsv": str(out_dir / f"dw_irf_alignout_calls_D{args.D}.tsv"),
        "alignin_candidate_tsv": str(out_dir / "dw_irf_alignin_candidates.tsv"),
        "center_only": args.center_only,
        "passed_centers_csv": str(out_dir / "dw_irf_passed_centers.csv"),
        "command": " ".join(shlex.quote(part) for part in command),
        "timeout_seconds": args.timeout_seconds,
        "hard_timeout_seconds": (args.timeout_seconds + 60.0) if args.timeout_seconds is not None else None,
        "runtime_seconds": runtime,
        "returncode": returncode,
        "error": error,
    }
    (out_dir / "dw_irf_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    (out_dir / "dw_irf_parameters.txt").write_text("\n".join(f"{k}={v}" for k, v in metadata.items()) + "\n")

    if returncode != 0:
        print(f"DW-IRF failed with return code {returncode}; see {stderr_path}", file=sys.stderr)
    return returncode


if __name__ == "__main__":
    raise SystemExit(main())
