#!/usr/bin/env python3
"""Per-chromosome DW-IRF sweep completion and storage report."""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path


DEFAULT_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def human_bytes(n: int) -> str:
    units = ["B", "K", "M", "G", "T"]
    value = float(n)
    for unit in units:
        if value < 1024 or unit == units[-1]:
            return f"{value:.0f}{unit}" if unit == "B" else f"{value:.2f}{unit}"
        value /= 1024
    return f"{n}B"


def parse_chroms(value: str | None) -> list[str]:
    if not value:
        return DEFAULT_CHROMS
    chroms = [item.strip() for item in value.replace(",", " ").split() if item.strip()]
    return chroms or DEFAULT_CHROMS


def count_lines(path: Path | None) -> int | None:
    if path is None or not path.exists():
        return None
    count = 0
    with path.open(errors="replace") as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                count += 1
    return count


def d_values_file(chrom_dir: Path) -> Path | None:
    candidates = sorted(chrom_dir.glob("d_values*.txt"))
    return candidates[0] if candidates else None


def tree_stats(path: Path) -> tuple[int, int, int, int, int]:
    total_bytes = 0
    file_count = 0
    alignin_files = 0
    alignout_files = 0
    mmap_files = 0
    if not path.exists():
        return total_bytes, file_count, alignin_files, alignout_files, mmap_files
    for base, _, files in os.walk(path):
        for name in files:
            file_count += 1
            file_path = Path(base) / name
            try:
                total_bytes += file_path.stat().st_size
            except OSError:
                pass
            if name.startswith("dw_irf_alignin_candidates"):
                alignin_files += 1
            elif name.startswith("dw_irf_alignout_calls"):
                alignout_files += 1
            if name.endswith(".mmap") or "mmap" in name:
                mmap_files += 1
    return total_bytes, file_count, alignin_files, alignout_files, mmap_files


def status_rows_from_file(path: Path) -> tuple[int, int, int | None, int | None, float]:
    completed = 0
    failed = 0
    min_d: int | None = None
    max_d: int | None = None
    runtime = 0.0
    if not path.exists():
        return completed, failed, min_d, max_d, runtime
    with path.open(newline="", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            try:
                d_value = int(row.get("D", ""))
            except ValueError:
                d_value = None
            try:
                exit_code = int(row.get("exit_code", "1"))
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
            if d_value is not None:
                min_d = d_value if min_d is None else min(min_d, d_value)
                max_d = d_value if max_d is None else max(max_d, d_value)
    return completed, failed, min_d, max_d, runtime


def status_from_tasks(chrom_dir: Path) -> tuple[int, int, int | None, int | None, float]:
    totals = [0, 0, None, None, 0.0]
    status_paths = sorted(chrom_dir.glob("task_outputs/task_*/run_status.tsv"))
    if not status_paths and (chrom_dir / "all_run_status.tsv").exists():
        status_paths = [chrom_dir / "all_run_status.tsv"]
    for path in status_paths:
        completed, failed, min_d, max_d, runtime = status_rows_from_file(path)
        totals[0] += completed
        totals[1] += failed
        if min_d is not None:
            totals[2] = min_d if totals[2] is None else min(totals[2], min_d)
        if max_d is not None:
            totals[3] = max_d if totals[3] is None else max(totals[3], max_d)
        totals[4] += runtime
    return totals[0], totals[1], totals[2], totals[3], totals[4]


def final_count(chrom_dir: Path) -> int | None:
    candidates = [
        chrom_dir / "tables" / "all_arm1000_contained_filtered_compact.tsv",
        chrom_dir / "tables" / "all_arm1000_exact_dedup_compact.tsv",
    ]
    for path in candidates:
        if path.exists():
            lines = count_lines(path)
            if lines is not None:
                return max(0, lines - 1)
    return None


def format_percent(completed: int, expected: int | None) -> str:
    if not expected:
        return "NA"
    return f"{100.0 * completed / expected:.3f}%"


def row_for_chrom(root: Path, chrom: str) -> dict[str, object]:
    chrom_dir = root / chrom
    expected = count_lines(d_values_file(chrom_dir))
    completed, failed, min_d, max_d, runtime = status_from_tasks(chrom_dir)
    total_bytes, file_count, alignin_files, alignout_files, mmap_files = tree_stats(chrom_dir)
    return {
        "chrom": chrom,
        "expected_d": expected if expected is not None else "NA",
        "completed_d": completed,
        "failed_d": failed,
        "percent_done": format_percent(completed, expected),
        "completed_D_range": f"{min_d}..{max_d}" if min_d is not None and max_d is not None else "none",
        "size": human_bytes(total_bytes),
        "size_bytes": total_bytes,
        "files": file_count,
        "alignin_files": alignin_files,
        "alignout_files": alignout_files,
        "mmap_files": mmap_files,
        "runtime_hours_sum": f"{runtime / 3600.0:.3f}" if runtime else "0.000",
        "final_calls": final_count(chrom_dir) if final_count(chrom_dir) is not None else "NA",
    }


def print_table(rows: list[dict[str, object]]) -> None:
    fields = [
        "chrom",
        "expected_d",
        "completed_d",
        "failed_d",
        "percent_done",
        "completed_D_range",
        "size",
        "files",
        "alignin_files",
        "alignout_files",
        "mmap_files",
        "runtime_hours_sum",
        "final_calls",
    ]
    widths = {field: len(field) for field in fields}
    for row in rows:
        for field in fields:
            widths[field] = max(widths[field], len(str(row[field])))
    print("  ".join(field.ljust(widths[field]) for field in fields))
    print("  ".join("-" * widths[field] for field in fields))
    for row in rows:
        print("  ".join(str(row[field]).ljust(widths[field]) for field in fields))


def write_tsv(rows: list[dict[str, object]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="Mode root containing chromosome dirs, e.g. .../dup_cache_only")
    parser.add_argument("--chroms", help="Optional whitespace/comma separated chromosome list")
    parser.add_argument("--tsv", type=Path, help="Optional TSV output path")
    parser.add_argument("--json", type=Path, help="Optional JSON output path")
    args = parser.parse_args()

    root = args.root.resolve()
    rows = [row_for_chrom(root, chrom) for chrom in parse_chroms(args.chroms)]
    expected_total = sum(int(row["expected_d"]) for row in rows if isinstance(row["expected_d"], int))
    completed_total = sum(int(row["completed_d"]) for row in rows)
    failed_total = sum(int(row["failed_d"]) for row in rows)
    size_total = sum(int(row["size_bytes"]) for row in rows)

    print(f"DW-IRF chromosome sweep status: {root}")
    print(f"Total: completed {completed_total}/{expected_total if expected_total else 'NA'} ({format_percent(completed_total, expected_total)}) failed={failed_total} size={human_bytes(size_total)}")
    print()
    print_table(rows)

    if args.tsv:
        write_tsv(rows, args.tsv)
        print(f"\nWrote TSV: {args.tsv}")
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps({"root": str(root), "rows": rows}, indent=2, sort_keys=True) + "\n")
        print(f"Wrote JSON: {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
