#!/usr/bin/env python3
"""Paper-oriented chrY IRF vs DW-IRF runtime benchmark.

This experiment keeps benchmark outputs compact. DW-IRF per-D directories are
removed after runtime/RSS and parsed-call counts are recorded.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path
from contextlib import contextmanager

try:
    import fcntl
except ImportError:  # pragma: no cover - Windows fallback, not used on Vista.
    fcntl = None


W = 1200
D_STEP = 2400
INTERVAL_SIZE = 1200
TUPLE_INDEX = 3
MAX_LENGTH = 100_000
SCORING_ARGS = ["2", "7", "7", "80", "10", "50"]
DEFAULT_LINEAR_LOOKBACKS = [50_000, 100_000, 150_000, 200_000, 250_000, 300_000, 350_000, 400_000]
DEFAULT_PARALLELISMS = [1, 2, 4, 8]


def repo_root(exp_dir: Path) -> Path:
    return exp_dir.parents[1]


def parse_int_list(text: str) -> list[int]:
    return [int(x) for x in text.replace(" ", ",").split(",") if x.strip()]


def read_json(path: Path) -> dict[str, object]:
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text())
    except Exception:
        return {}


def run_measured(
    repo: Path,
    exp_dir: Path,
    cmd: list[str],
    cwd: Path,
    stdout: Path,
    stderr: Path,
    usage_json: Path,
    env: dict[str, str] | None,
    timeout_seconds: int,
    memory_mb: int,
) -> dict[str, object]:
    helper = exp_dir / "measure_command.py"
    helper_cmd = [
        sys.executable,
        str(helper),
        "--cwd",
        str(cwd),
        "--stdout",
        str(stdout),
        "--stderr",
        str(stderr),
        "--json",
        str(usage_json),
        "--timeout-seconds",
        str(timeout_seconds),
        "--max-address-space-mb",
        str(memory_mb),
        "--",
        *cmd,
    ]
    subprocess.run(helper_cmd, cwd=repo, env=env, check=False)
    return read_json(usage_json)


def d_values(max_lookback: int) -> list[int]:
    values = list(range(0, max_lookback + 1, D_STEP))
    if values[-1] != max_lookback:
        values.append(max_lookback)
    return values


def irf_tuple_params(max_lookback: int) -> dict[str, int]:
    return {"t4": 0, "t5": 0, "t7": max(0, max_lookback - 4800)}


def count_numeric_rows(path: Path) -> int:
    if not path.exists():
        return 0
    opener = gzip.open if path.suffix == ".gz" else open
    count = 0
    with opener(path, "rt", errors="replace") as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 10:
                continue
            try:
                [float(x) for x in fields[:10]]
            except ValueError:
                continue
            count += 1
    return count


def safe_unlink(path: Path) -> None:
    try:
        path.unlink()
    except FileNotFoundError:
        pass


def run_original_irf(
    repo: Path,
    exp_dir: Path,
    fasta: Path,
    irf_binary: Path,
    max_lookback: int,
    timeout_seconds: int,
    memory_mb: int,
    resume: bool,
) -> dict[str, object]:
    run_dir = exp_dir / "runs" / f"max{max_lookback}" / "irf_original"
    meta_path = run_dir / "run_metadata.json"
    if resume and meta_path.exists():
        return read_json(meta_path)
    run_dir.mkdir(parents=True, exist_ok=True)
    local_fasta = run_dir / "chrY.hs1.fa"
    if not local_fasta.exists():
        local_fasta.symlink_to(fasta)
    tuple_params = irf_tuple_params(max_lookback)
    cmd = [
        str(irf_binary),
        local_fasta.name,
        *SCORING_ARGS,
        str(MAX_LENGTH),
        str(max_lookback),
        "-d",
        "-h",
        "-ngs",
        "-r0",
        "-t4",
        str(tuple_params["t4"]),
        "-t5",
        str(tuple_params["t5"]),
        "-t7",
        str(tuple_params["t7"]),
    ]
    usage = run_measured(
        repo,
        exp_dir,
        cmd,
        run_dir,
        run_dir / "irf.stdout.txt",
        run_dir / "irf.stderr.txt",
        run_dir / "irf.rusage.json",
        env=None,
        timeout_seconds=timeout_seconds,
        memory_mb=memory_mb,
    )
    output_rows = 0
    for dat in run_dir.glob("*.dat"):
        output_rows += count_numeric_rows(dat)
        safe_unlink(dat)
    safe_unlink(run_dir / "irf.stdout.txt")
    row = {
        "benchmark": "linear_runtime",
        "method": "IRF original",
        "mode": "single_run",
        "max_lookback_bp": max_lookback,
        "max_spacer_bp": max_lookback,
        "D_step_bp": "",
        "D_count": "",
        "parallelism": 1,
        "shared_cache": "NA",
        "W": "",
        "interval_size": "original_fixed_intervals_max_2400",
        "tuple_index": "original_all_tuples_t4_t5_minimal_t7_capped",
        "max_length": MAX_LENGTH,
        "max_loop": max_lookback,
        "irf_t4": tuple_params["t4"],
        "irf_t5": tuple_params["t5"],
        "irf_t7": tuple_params["t7"],
        "effective_t4_tuplemaxdistance": tuple_params["t4"] + 80,
        "effective_t5_tuplemaxdistance": tuple_params["t5"] + 320,
        "effective_t7_tuplemaxdistance": tuple_params["t7"] + 4800,
        "runtime_seconds": usage.get("runtime_seconds", ""),
        "peak_rss_bytes": usage.get("peak_rss_bytes", ""),
        "peak_rss_mb": usage.get("peak_rss_mb", ""),
        "max_child_peak_rss_bytes": "",
        "max_child_peak_rss_mb": "",
        "estimated_parallel_peak_rss_bytes": "",
        "estimated_parallel_peak_rss_mb": "",
        "returncode": usage.get("returncode", ""),
        "timed_out": usage.get("timed_out", ""),
        "timeout_seconds": usage.get("timeout_seconds", timeout_seconds),
        "max_address_space_mb": usage.get("max_address_space_mb", memory_mb),
        "sweep_timed_out": "",
        "sweep_timeout_seconds": "",
        "output_rows": output_rows,
        "run_dir": str(run_dir),
    }
    meta_path.write_text(json.dumps(row, indent=2, sort_keys=True) + "\n")
    return row


def dwirf_env(mmap_path: Path) -> dict[str, str]:
    env = os.environ.copy()
    env.update(
        {
            "DW_IRF_MIN_REPORT_ARM": "0",
            "DW_IRF_POST_ALIGNOUT_CONTAINMENT": "1",
            "DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS": "1",
            "DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS": str(W),
            "DW_IRF_DUP_REJECTION_CACHE_RADIUS": str(W),
            "DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER": "1",
            "DW_IRF_VERBOSE_SHARED_CACHE_AUDIT": "0",
            "DW_IRF_KEEP_ALIGNIN_CANDIDATES": "0",
            "DW_IRF_KEEP_ALIGNOUT_CALLS": "0",
            "DW_IRF_KEEP_RAW_STDOUT": "0",
            "DW_IRF_KEEP_BULKY_DIAGNOSTICS": "0",
            "DW_IRF_KEEP_MMAP": "0",
            "DW_IRF_KEEP_FAILED_MMAP": "0",
            "DW_IRF_SHARED_IR_CACHE_MODE": "shared",
            "DW_IRF_SHARED_IR_CACHE_MMAP_PATH": str(mmap_path),
            "DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY": "1000000",
        }
    )
    return env


def run_dwirf_one(
    repo: Path,
    exp_dir: Path,
    fasta: Path,
    run_root: Path,
    mmap_path: Path,
    max_lookback: int,
    d_value: int,
    timeout_seconds: int,
    memory_mb: int,
    keep_per_d_dirs: bool,
) -> dict[str, object]:
    run_dir = run_root / "runs" / f"D{d_value}_W{W}"
    run_dir.mkdir(parents=True, exist_ok=True)
    env = dwirf_env(mmap_path)
    cmd = [
        sys.executable,
        str(repo.parent / "algorithms/DW-IRF/run_dw_irf.py"),
        "--fasta",
        str(fasta),
        "--D",
        str(d_value),
        "--W",
        str(W),
        "--interval-size",
        str(INTERVAL_SIZE),
        "--tuple-index",
        str(TUPLE_INDEX),
        "--out-dir",
        str(run_dir),
        "--no-build",
        "--shared-ir-cache",
        "shared",
        "--shared-ir-cache-mmap-path",
        str(mmap_path),
        "--shared-ir-cache-mmap-capacity",
        "1000000",
        "--no-shared-ir-cache-audit-logs",
        "--",
        *SCORING_ARGS,
        str(MAX_LENGTH),
        str(max_lookback),
        "-d",
        "-h",
        "-ngs",
        "-r0",
    ]
    usage = run_measured(
        repo,
        exp_dir,
        cmd,
        repo,
        run_dir / "dw_irf.wrapper.stdout.txt",
        run_dir / "dw_irf.wrapper.stderr.txt",
        run_dir / "dw_irf.rusage.json",
        env=env,
        timeout_seconds=timeout_seconds,
        memory_mb=memory_mb,
    )
    if int(usage.get("returncode", 1)) == 0:
        subprocess.run(
            [
                sys.executable,
                str(repo.parent / "algorithms/DW-IRF/tacc/compact_parse_run.py"),
                "--run-dir",
                str(run_dir),
                "--D",
                str(d_value),
                "--W",
                str(W),
                "--interval-size",
                str(INTERVAL_SIZE),
                "--chrom",
                "chrY",
                "--delete-bulky",
            ],
            cwd=repo,
            env=env,
            stdout=subprocess.DEVNULL,
            check=False,
        )
    count_path = run_dir / "parsed_call_count.txt"
    try:
        parsed = int(count_path.read_text().strip())
    except Exception:
        parsed = 0
    row = {
        "D": d_value,
        "runtime_seconds": usage.get("runtime_seconds", ""),
        "peak_rss_bytes": usage.get("peak_rss_bytes", ""),
        "peak_rss_mb": usage.get("peak_rss_mb", ""),
        "returncode": usage.get("returncode", ""),
        "timed_out": usage.get("timed_out", ""),
        "timeout_seconds": usage.get("timeout_seconds", timeout_seconds),
        "max_address_space_mb": usage.get("max_address_space_mb", memory_mb),
        "parsed_calls": parsed,
        "run_dir": str(run_dir),
    }
    if keep_per_d_dirs:
        (run_dir / "compact_runtime_row.json").write_text(json.dumps(row, indent=2, sort_keys=True) + "\n")
    else:
        shutil.rmtree(run_dir, ignore_errors=True)
    return row


def write_dwirf_detail(path: Path, rows: list[dict[str, object]]) -> None:
    fields = [
        "D",
        "runtime_seconds",
        "peak_rss_bytes",
        "peak_rss_mb",
        "returncode",
        "timed_out",
        "timeout_seconds",
        "max_address_space_mb",
        "parsed_calls",
        "run_dir",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_dwirf_sweep(
    repo: Path,
    exp_dir: Path,
    fasta: Path,
    benchmark: str,
    max_lookback: int,
    parallelism: int,
    timeout_seconds: int,
    memory_mb: int,
    resume: bool,
    keep_per_d_dirs: bool,
) -> dict[str, object]:
    run_root = exp_dir / "runs" / f"max{max_lookback}" / f"dwirf_parallel{parallelism}"
    meta_path = run_root / "run_metadata.json"
    if resume and meta_path.exists():
        return read_json(meta_path)
    run_root.mkdir(parents=True, exist_ok=True)
    mmap_path = run_root / "shared_cache.mmap"
    ds = d_values(max_lookback)
    (run_root / "d_values.txt").write_text("".join(f"{d}\n" for d in ds))
    start = time.time()
    rows: list[dict[str, object]] = []
    with ThreadPoolExecutor(max_workers=parallelism) as pool:
        pending = set()
        ds_iter = iter(ds)

        def submit_next() -> bool:
            try:
                d_value = next(ds_iter)
            except StopIteration:
                return False
            pending.add(
                pool.submit(
                    run_dwirf_one,
                    repo,
                    exp_dir,
                    fasta,
                    run_root,
                    mmap_path,
                    max_lookback,
                    d_value,
                    timeout_seconds,
                    memory_mb,
                    keep_per_d_dirs,
                )
            )
            return True

        for _ in range(parallelism):
            if not submit_next():
                break
        while pending:
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                rows.append(future.result())
            while len(pending) < parallelism:
                if not submit_next():
                    break
    runtime = time.time() - start
    rows.sort(key=lambda r: int(r["D"]))
    write_dwirf_detail(run_root / "per_d_runtime.tsv", rows)
    safe_unlink(mmap_path)
    peak_values = [int(r["peak_rss_bytes"]) for r in rows if str(r.get("peak_rss_bytes", "")).strip()]
    max_child_peak = max(peak_values) if peak_values else ""
    estimated_parallel_peak = sum(sorted(peak_values, reverse=True)[:parallelism]) if peak_values else ""
    returncodes = [int(r["returncode"]) for r in rows if str(r.get("returncode", "")).strip()]
    any_timeout = any(str(r.get("timed_out", "")).lower() == "true" for r in rows)
    row = {
        "benchmark": benchmark,
        "method": "DW-IRF",
        "mode": f"parallel{parallelism}",
        "max_lookback_bp": max_lookback,
        "max_spacer_bp": max_lookback,
        "D_step_bp": D_STEP,
        "D_count": len(ds),
        "parallelism": parallelism,
        "shared_cache": "shared_mmap",
        "W": W,
        "interval_size": INTERVAL_SIZE,
        "tuple_index": TUPLE_INDEX,
        "max_length": MAX_LENGTH,
        "max_loop": max_lookback,
        "irf_t4": "",
        "irf_t5": "",
        "irf_t7": "",
        "effective_t4_tuplemaxdistance": "",
        "effective_t5_tuplemaxdistance": "",
        "effective_t7_tuplemaxdistance": "",
        "runtime_seconds": runtime,
        "peak_rss_bytes": estimated_parallel_peak,
        "peak_rss_mb": round(estimated_parallel_peak / (1024 * 1024), 3) if estimated_parallel_peak != "" else "",
        "max_child_peak_rss_bytes": max_child_peak,
        "max_child_peak_rss_mb": round(max_child_peak / (1024 * 1024), 3) if max_child_peak != "" else "",
        "estimated_parallel_peak_rss_bytes": estimated_parallel_peak,
        "estimated_parallel_peak_rss_mb": round(estimated_parallel_peak / (1024 * 1024), 3) if estimated_parallel_peak != "" else "",
        "returncode": max(returncodes) if returncodes else "",
        "timed_out": any_timeout,
        "timeout_seconds": timeout_seconds,
        "max_address_space_mb": memory_mb,
        "sweep_timed_out": any_timeout,
        "sweep_timeout_seconds": "",
        "output_rows": sum(int(r["parsed_calls"]) for r in rows),
        "run_dir": str(run_root),
    }
    meta_path.write_text(json.dumps(row, indent=2, sort_keys=True) + "\n")
    return row


SUMMARY_FIELDS = [
    "benchmark",
    "method",
    "mode",
    "max_lookback_bp",
    "max_spacer_bp",
    "D_step_bp",
    "D_count",
    "parallelism",
    "shared_cache",
    "W",
    "interval_size",
    "tuple_index",
    "max_length",
    "max_loop",
    "irf_t4",
    "irf_t5",
    "irf_t7",
    "effective_t4_tuplemaxdistance",
    "effective_t5_tuplemaxdistance",
    "effective_t7_tuplemaxdistance",
    "runtime_seconds",
    "peak_rss_bytes",
    "peak_rss_mb",
    "max_child_peak_rss_bytes",
    "max_child_peak_rss_mb",
    "estimated_parallel_peak_rss_bytes",
    "estimated_parallel_peak_rss_mb",
    "returncode",
    "timed_out",
    "timeout_seconds",
    "max_address_space_mb",
    "sweep_timed_out",
    "sweep_timeout_seconds",
    "output_rows",
    "run_dir",
]


def append_summary(exp_dir: Path, rows: list[dict[str, object]]) -> None:
    with summary_lock(exp_dir):
        append_summary_unlocked(exp_dir, rows)


@contextmanager
def summary_lock(exp_dir: Path):
    lock_path = exp_dir / "runtime_summary.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("w") as handle:
        if fcntl is not None:
            fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            if fcntl is not None:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def append_summary_unlocked(exp_dir: Path, rows: list[dict[str, object]]) -> None:
    summary = exp_dir / "runtime_summary.tsv"
    old: dict[tuple[str, str, int, int], dict[str, object]] = {}
    if summary.exists():
        with summary.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = (row["benchmark"], row["method"] + row["mode"], int(row["max_lookback_bp"]), int(row["parallelism"]))
                old[key] = row
    for row in rows:
        key = (str(row["benchmark"]), str(row["method"]) + str(row["mode"]), int(row["max_lookback_bp"]), int(row["parallelism"]))
        old[key] = row
    out_rows = list(old.values())
    out_rows.sort(key=lambda r: (str(r["benchmark"]), int(r["max_lookback_bp"]), str(r["method"]), int(r["parallelism"])))
    with summary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=SUMMARY_FIELDS, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(out_rows)
    (exp_dir / "runtime_summary.json").write_text(json.dumps(out_rows, indent=2, sort_keys=True) + "\n")


def rebuild_summary_from_metadata(exp_dir: Path) -> None:
    rows: list[dict[str, object]] = []
    for path in sorted((exp_dir / "runs").glob("max*/irf_original/run_metadata.json")):
        row = read_json(path)
        if row:
            rows.append(row)
    for path in sorted((exp_dir / "runs").glob("max*/dwirf_parallel*/run_metadata.json")):
        row = read_json(path)
        if row:
            rows.append(row)
    with summary_lock(exp_dir):
        append_summary_unlocked(exp_dir, rows)


def combine_per_d(exp_dir: Path) -> None:
    out = exp_dir / "dwirf_per_d_runtime_all.tsv"
    fields = ["benchmark", "max_lookback_bp", "parallelism", "D", "runtime_seconds", "peak_rss_mb", "returncode", "timed_out", "parsed_calls", "run_dir"]
    rows: list[dict[str, object]] = []
    for path in sorted((exp_dir / "runs").glob("max*/dwirf_parallel*/per_d_runtime.tsv")):
        max_lookback = int(path.parents[1].name.removeprefix("max"))
        parallelism = int(path.parent.name.removeprefix("dwirf_parallel"))
        meta = read_json(path.parent / "run_metadata.json")
        benchmark = meta.get("benchmark", "")
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows.append(
                    {
                        "benchmark": benchmark,
                        "max_lookback_bp": max_lookback,
                        "parallelism": parallelism,
                        **row,
                    }
                )
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["linear", "parallelism", "collect"], required=True)
    parser.add_argument("--fasta", type=Path, help="Native CHM13v2 chromosome Y FASTA.")
    parser.add_argument("--irf-binary", type=Path, default=os.environ.get("IRF_BINARY"),
                        help="Upstream IRF 3.09 executable for the linear comparison.")
    parser.add_argument("--max-lookbacks", default=",".join(str(x) for x in DEFAULT_LINEAR_LOOKBACKS))
    parser.add_argument("--parallelisms", default=",".join(str(x) for x in DEFAULT_PARALLELISMS))
    parser.add_argument("--dwirf-linear-parallelism", type=int, default=8)
    parser.add_argument("--irf-timeout-seconds", type=int, default=86_400)
    parser.add_argument("--dwirf-timeout-seconds", type=int, default=21_600)
    parser.add_argument("--memory-mb", type=int, default=32_768)
    parser.add_argument("--skip-irf", action="store_true")
    parser.add_argument("--skip-dwirf", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--keep-per-d-dirs", action="store_true")
    args = parser.parse_args()

    exp_dir = Path(__file__).resolve().parent
    repo = repo_root(exp_dir)
    rows: list[dict[str, object]] = []
    if args.mode == "collect":
        rebuild_summary_from_metadata(exp_dir)
        combine_per_d(exp_dir)
        return 0
    data_dir = Path(os.environ.get("DWIRF_DATA_DIR", repo / "data"))
    fasta = (args.fasta or data_dir / "t2t_hs1/chrY.hs1.fa").resolve()
    if not fasta.is_file():
        parser.error(f"FASTA not found: {fasta}")
    if args.mode == "linear" and not args.skip_irf:
        if args.irf_binary is None or not os.access(args.irf_binary, os.X_OK):
            parser.error("--irf-binary or IRF_BINARY must point to an executable upstream IRF 3.09 binary")
        args.irf_binary = args.irf_binary.resolve()
    subprocess.run(["make", "-C", str(repo.parent / "algorithms/DW-IRF/full_source"), "dw_irf"], check=True)
    if args.mode == "linear":
        for max_lookback in parse_int_list(args.max_lookbacks):
            if not args.skip_irf:
                rows.append(run_original_irf(repo, exp_dir, fasta, args.irf_binary, max_lookback, args.irf_timeout_seconds, args.memory_mb, args.resume))
                append_summary(exp_dir, rows)
            if not args.skip_dwirf:
                rows.append(
                    run_dwirf_sweep(
                        repo,
                        exp_dir,
                        fasta,
                        "linear_runtime",
                        max_lookback,
                        args.dwirf_linear_parallelism,
                        args.dwirf_timeout_seconds,
                        args.memory_mb,
                        args.resume,
                        args.keep_per_d_dirs,
                    )
                )
                append_summary(exp_dir, rows)
    elif args.mode == "parallelism":
        max_values = parse_int_list(args.max_lookbacks)
        if len(max_values) != 1:
            raise SystemExit("--mode parallelism expects exactly one --max-lookbacks value")
        max_lookback = max_values[0]
        for parallelism in parse_int_list(args.parallelisms):
            rows.append(
                run_dwirf_sweep(
                    repo,
                    exp_dir,
                    fasta,
                    "parallelizability",
                    max_lookback,
                    parallelism,
                    args.dwirf_timeout_seconds,
                    args.memory_mb,
                    args.resume,
                    args.keep_per_d_dirs,
                )
            )
            append_summary(exp_dir, rows)
    append_summary(exp_dir, rows)
    combine_per_d(exp_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
