#!/usr/bin/env python3
"""Compact DW-IRF sweep progress, footprint, inode, and memory report."""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
from collections import defaultdict
from pathlib import Path


DEFAULT_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def human_bytes(n: int) -> str:
    units = ["B", "K", "M", "G", "T"]
    value = float(n)
    for unit in units:
        if value < 1024 or unit == units[-1]:
            return f"{value:.0f}{unit}" if unit == "B" else f"{value:.2f}{unit}"
        value /= 1024.0
    return f"{n}B"


def parse_chroms(value: str | None) -> list[str]:
    if not value:
        return DEFAULT_CHROMS
    chroms = [item.strip() for item in value.replace(",", " ").split() if item.strip()]
    return chroms or DEFAULT_CHROMS


def detect_mode_root(root: Path, mode: str) -> Path:
    return root / mode if (root / mode).is_dir() else root


def read_submission(root: Path) -> dict[str, object]:
    path = root / "submission.json"
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text())
    except json.JSONDecodeError:
        return {}


def read_plan(root: Path) -> dict[str, dict[str, int]]:
    path = root / "production_plan" / "per_chrom_task_plan.tsv"
    plan: dict[str, dict[str, int]] = {}
    if not path.exists():
        return plan
    with path.open(newline="", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            chrom = row.get("chrom", "")
            if not chrom:
                continue
            plan[chrom] = {
                "expected_d": int(row.get("expected_d_values", "0") or 0),
                "planned_tasks": int(row.get("n_tasks", "0") or 0),
                "values_per_task": int(row.get("values_per_task", "0") or 0),
            }
    return plan


def read_manifest(root: Path) -> dict[int, str]:
    path = root / "production_plan" / "global_task_manifest.tsv"
    mapping: dict[int, str] = {}
    if not path.exists():
        return mapping
    with path.open(newline="", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            try:
                task_id = int(row.get("task_id", ""))
            except ValueError:
                continue
            chrom = row.get("chrom", "")
            if chrom:
                mapping[task_id] = chrom
    return mapping


def read_task_d_counts(root: Path) -> dict[int, int]:
    """Return exact D-value count for each global task id from batch files."""
    counts: dict[int, int] = {}
    manifest = root / "production_plan" / "global_task_manifest.tsv"
    if manifest.exists():
        with manifest.open(newline="", errors="replace") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                try:
                    task_id = int(row.get("task_id", ""))
                    counts[task_id] = int(row.get("n_d_values", "0") or 0)
                except ValueError:
                    continue
        if counts:
            return counts
    batch_root = root / "production_plan" / "d_batches"
    if not batch_root.exists():
        return counts
    for path in batch_root.glob("chr*/task_*.txt"):
        match = re.search(r"task_(\d+)\.txt$", path.name)
        if not match:
            continue
        task_id = int(match.group(1))
        n = 0
        with path.open(errors="replace") as handle:
            for line in handle:
                line = line.strip()
                if line and not line.startswith("#"):
                    n += 1
        counts[task_id] = n
    return counts


def count_d_values(chrom_dir: Path) -> int:
    candidates = sorted(chrom_dir.glob("d_values*.txt"))
    if not candidates:
        return 0
    count = 0
    with candidates[0].open(errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if line and not line.startswith("#"):
                count += 1
    return count


def status_file_rows(path: Path) -> tuple[int, int, float]:
    completed = 0
    failed = 0
    runtime = 0.0
    if not path.exists():
        return completed, failed, runtime
    with path.open(newline="", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            try:
                exit_code = int(row.get("exit_code", "1") or 1)
            except ValueError:
                exit_code = 1
            try:
                runtime += float(row.get("runtime_seconds", "0") or 0)
            except ValueError:
                pass
            if exit_code == 0:
                completed += 1
            else:
                failed += 1
    return completed, failed, runtime


def status_for_chrom(chrom_dir: Path) -> tuple[int, int, float]:
    paths = sorted(chrom_dir.glob("task_outputs/task_*/run_status.tsv"))
    if not paths and (chrom_dir / "all_run_status.tsv").exists():
        paths = [chrom_dir / "all_run_status.tsv"]
    completed = 0
    failed = 0
    runtime = 0.0
    for path in paths:
        c, f, r = status_file_rows(path)
        completed += c
        failed += f
        runtime += r
    return completed, failed, runtime


def driver_status(root: Path, task_to_chrom: dict[int, str], task_d_counts: dict[int, int]) -> dict[str, dict[str, int]]:
    rows: dict[str, dict[str, int]] = defaultdict(
        lambda: {"tasks_finished": 0, "tasks_failed": 0, "driver_completed_d": 0, "driver_failed_d": 0}
    )
    path = root / "logs" / "multinode_driver_status.tsv"
    if not path.exists():
        return rows
    with path.open(newline="", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            try:
                task_id = int(row.get("task_id", ""))
                status = int(row.get("status", "1") or 1)
            except ValueError:
                continue
            chrom = task_to_chrom.get(task_id)
            if not chrom:
                continue
            d_count = task_d_counts.get(task_id, 0)
            rows[chrom]["tasks_finished"] += 1
            if status != 0:
                rows[chrom]["tasks_failed"] += 1
                rows[chrom]["driver_failed_d"] += d_count
            else:
                rows[chrom]["driver_completed_d"] += d_count
    return rows


TASK_LOG_RE = re.compile(r"manifest-task-(\d+)\.out$")


def active_task_logs(root: Path, task_to_chrom: dict[int, str]) -> dict[str, int]:
    counts: dict[str, int] = defaultdict(int)
    log_dir = root / "logs"
    if not log_dir.exists():
        return counts
    for path in log_dir.glob("manifest-task-*.out"):
        match = TASK_LOG_RE.search(path.name)
        if not match:
            continue
        chrom = task_to_chrom.get(int(match.group(1)))
        if chrom:
            counts[chrom] += 1
    return counts


def tree_stats(path: Path) -> dict[str, int]:
    stats = {
        "bytes": 0,
        "entries": 0,
        "files": 0,
        "dirs": 0,
        "alignin_files": 0,
        "alignout_files": 0,
        "mmap_files": 0,
        "large_files": 0,
    }
    if not path.exists():
        return stats
    for base, dirs, files in os.walk(path):
        stats["entries"] += 1
        stats["dirs"] += 1
        for name in files:
            stats["entries"] += 1
            stats["files"] += 1
            file_path = Path(base) / name
            try:
                size = file_path.stat().st_size
            except OSError:
                size = 0
            stats["bytes"] += size
            if size >= 20 * 1024 * 1024:
                stats["large_files"] += 1
            if name.startswith("dw_irf_alignin_candidates"):
                stats["alignin_files"] += 1
            elif name.startswith("dw_irf_alignout_calls"):
                stats["alignout_files"] += 1
            if name.endswith(".mmap") or "mmap" in name:
                stats["mmap_files"] += 1
    return stats


def percent(done: int, expected: int) -> str:
    if expected <= 0:
        return "NA"
    return f"{100.0 * done / expected:.3f}%"


def run_command(args: list[str]) -> str:
    try:
        return subprocess.check_output(args, text=True, stderr=subprocess.DEVNULL, timeout=10)
    except Exception:
        return ""


def slurm_memory(job_id: str | None) -> dict[str, str]:
    if not job_id:
        return {}
    result: dict[str, str] = {"job_id": job_id}
    squeue = run_command(["squeue", "-j", job_id, "-h", "-o", "%T|%M|%D|%R"])
    if squeue.strip():
        parts = squeue.strip().split("|", 3)
        if len(parts) == 4:
            result.update({"state": parts[0], "elapsed": parts[1], "nodes": parts[2], "reason": parts[3]})
    sstat = run_command(
        [
            "sstat",
            "-j",
            job_id,
            "--noheader",
            "--parsable2",
            "--format=JobID,AveRSS,MaxRSS,AveVMSize,MaxVMSize",
        ]
    )
    lines = [line for line in sstat.splitlines() if line.strip()]
    if lines:
        result["sstat_rows"] = str(len(lines))
        for line in lines[:5]:
            fields = line.split("|")
            if len(fields) >= 5:
                result.setdefault("AveRSS", fields[1])
                result.setdefault("MaxRSS", fields[2])
                result.setdefault("AveVMSize", fields[3])
                result.setdefault("MaxVMSize", fields[4])
                break
    sacct = run_command(
        [
            "sacct",
            "-j",
            job_id,
            "--noheader",
            "--parsable2",
            "--format=JobID,State,Elapsed,MaxRSS,AveRSS,ReqMem,AllocTRES",
        ]
    )
    if sacct.strip():
        result["sacct"] = "; ".join(line.strip() for line in sacct.splitlines() if line.strip())[:2000]
    return result


def compact_outputs(chrom_dir: Path) -> dict[str, object]:
    tables_dir = chrom_dir / "tables"
    kept = tables_dir / "all_arm1000_contained_filtered_compact.tsv"
    dedup = tables_dir / "all_arm1000_exact_dedup_compact.tsv"
    removed = tables_dir / "contained_removed_calls_compact.tsv"
    summary_json = chrom_dir / "compact_filter_summary.json"
    sweep_json = chrom_dir / "sweep_summary.json"
    final_calls: object = "NA"
    input_calls: object = "NA"
    removed_calls: object = "NA"
    if summary_json.exists():
        try:
            data = json.loads(summary_json.read_text())
            final_calls = data.get("contained_filtered_final_count", "NA")
            input_calls = data.get("input_arm_ge_1000_calls", "NA")
            removed_calls = data.get("contained_removed_calls", "NA")
        except json.JSONDecodeError:
            pass
    return {
        "combined_ir_table": kept.exists(),
        "combined_dedup_table": dedup.exists(),
        "combined_removed_table": removed.exists(),
        "combined_summary_json": summary_json.exists(),
        "combined_sweep_json": sweep_json.exists(),
        "combined_ready": kept.exists() and summary_json.exists(),
        "final_calls": final_calls,
        "input_arm_ge_1000_calls": input_calls,
        "contained_removed_calls": removed_calls,
    }


def write_tsv(rows: list[dict[str, object]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Sweep root, e.g. .../full_genome_sweep... or .../dup_cache_only")
    parser.add_argument("--mode", default="dup_cache_only")
    parser.add_argument("--chroms", help="Whitespace/comma-separated chromosome list")
    parser.add_argument("--job-id", help="Slurm job id. Default: submission.json job_id if present")
    parser.add_argument("--tsv", type=Path, help="Optional per-chromosome TSV path")
    parser.add_argument("--json", type=Path, help="Optional JSON report path")
    args = parser.parse_args()

    root = args.root.resolve()
    mode_root = detect_mode_root(root, args.mode)
    submission = read_submission(root)
    job_id = args.job_id or str(submission.get("job_id", "") or "")
    plan = read_plan(root)
    task_to_chrom = read_manifest(root)
    task_d_counts = read_task_d_counts(root)
    finished_by_chrom = driver_status(root, task_to_chrom, task_d_counts)
    active_by_chrom = active_task_logs(root, task_to_chrom)
    chroms = parse_chroms(args.chroms or str(submission.get("chromosomes", "") or ""))

    rows: list[dict[str, object]] = []
    for chrom in chroms:
        chrom_dir = mode_root / chrom
        expected = plan.get(chrom, {}).get("expected_d", 0) or count_d_values(chrom_dir)
        planned_tasks = plan.get(chrom, {}).get("planned_tasks", 0)
        completed, failed, runtime = status_for_chrom(chrom_dir)
        stats = tree_stats(chrom_dir)
        finished = finished_by_chrom.get(chrom, {}).get("tasks_finished", 0)
        task_failed = finished_by_chrom.get(chrom, {}).get("tasks_failed", 0)
        driver_completed = finished_by_chrom.get(chrom, {}).get("driver_completed_d", 0)
        driver_failed = finished_by_chrom.get(chrom, {}).get("driver_failed_d", 0)
        if driver_completed or driver_failed:
            completed = driver_completed
            failed = driver_failed
        active = active_by_chrom.get(chrom, 0)
        compact = compact_outputs(chrom_dir)
        rows.append(
            {
                "chrom": chrom,
                "expected_d": expected,
                "completed_d": completed,
                "failed_d": failed,
                "completion_percent": percent(completed, expected),
                "planned_tasks": planned_tasks,
                "tasks_finished": finished,
                "task_completion_percent": percent(finished, planned_tasks),
                "tasks_failed": task_failed,
                "active_task_logs": active,
                **compact,
                "runtime_hours_sum": f"{runtime / 3600.0:.3f}",
                "output_size": human_bytes(stats["bytes"]),
                "output_bytes": stats["bytes"],
                "entries": stats["entries"],
                "files": stats["files"],
                "dirs": stats["dirs"],
                "large_files_ge20M": stats["large_files"],
                "alignin_files": stats["alignin_files"],
                "alignout_files": stats["alignout_files"],
                "mmap_files": stats["mmap_files"],
            }
        )

    totals = {
        "expected_d": sum(int(row["expected_d"]) for row in rows),
        "completed_d": sum(int(row["completed_d"]) for row in rows),
        "failed_d": sum(int(row["failed_d"]) for row in rows),
        "output_bytes": sum(int(row["output_bytes"]) for row in rows),
        "entries": sum(int(row["entries"]) for row in rows),
        "files": sum(int(row["files"]) for row in rows),
        "large_files_ge20M": sum(int(row["large_files_ge20M"]) for row in rows),
        "alignin_files": sum(int(row["alignin_files"]) for row in rows),
        "alignout_files": sum(int(row["alignout_files"]) for row in rows),
        "mmap_files": sum(int(row["mmap_files"]) for row in rows),
        "planned_tasks": sum(int(row["planned_tasks"]) for row in rows),
        "tasks_finished": sum(int(row["tasks_finished"]) for row in rows),
        "combined_ready_chroms": sum(1 for row in rows if row["combined_ready"]),
        "chroms": len(rows),
    }
    memory = slurm_memory(job_id)

    print(f"DW-IRF resource status: {root}")
    print(
        "Total: "
        f"{totals['completed_d']}/{totals['expected_d']} D values "
        f"({percent(totals['completed_d'], totals['expected_d'])}), "
        f"tasks={totals['tasks_finished']}/{totals['planned_tasks']} "
        f"({percent(totals['tasks_finished'], totals['planned_tasks'])}), "
        f"combined={totals['combined_ready_chroms']}/{totals['chroms']} chroms, "
        f"failed={totals['failed_d']}, size={human_bytes(totals['output_bytes'])}, "
        f"entries={totals['entries']}, files={totals['files']}"
    )
    if memory:
        mem_bits = ", ".join(f"{k}={v}" for k, v in memory.items() if k != "sacct")
        print(f"Slurm/memory: {mem_bits}")
    print()

    fields = [
        "chrom",
        "completion_percent",
        "completed_d",
        "expected_d",
        "failed_d",
        "tasks_finished",
        "planned_tasks",
        "task_completion_percent",
        "combined_ready",
        "final_calls",
        "contained_removed_calls",
        "active_task_logs",
        "output_size",
        "entries",
        "files",
        "large_files_ge20M",
        "alignin_files",
        "alignout_files",
        "mmap_files",
        "runtime_hours_sum",
    ]
    widths = {field: len(field) for field in fields}
    for row in rows:
        for field in fields:
            widths[field] = max(widths[field], len(str(row[field])))
    print("  ".join(field.ljust(widths[field]) for field in fields))
    print("  ".join("-" * widths[field] for field in fields))
    for row in rows:
        print("  ".join(str(row[field]).ljust(widths[field]) for field in fields))

    if args.tsv:
        write_tsv(rows, args.tsv)
        print(f"\nWrote TSV: {args.tsv}")
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        payload = {"root": str(root), "mode_root": str(mode_root), "totals": totals, "memory": memory, "rows": rows}
        args.json.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
        print(f"Wrote JSON: {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
