#!/usr/bin/env python3
"""Report DW-IRF sweep completion, output footprint, and compact call distributions."""
from __future__ import annotations

import argparse
import csv
import json
import os
import statistics as stats
from collections import Counter
from pathlib import Path
from typing import Iterable


def human_bytes(n: int) -> str:
    units = ["B", "K", "M", "G", "T"]
    value = float(n)
    for unit in units:
        if value < 1024 or unit == units[-1]:
            return f"{value:.1f}{unit}" if unit == "B" else f"{value:.2f}{unit}"
        value /= 1024
    return f"{n}B"


def tree_size(path: Path) -> int:
    total = 0
    if not path.exists():
        return 0
    for root, _, files in os.walk(path):
        for name in files:
            try:
                total += (Path(root) / name).stat().st_size
            except OSError:
                pass
    return total


def find_d_values(root: Path) -> Path | None:
    candidates = sorted(root.glob("d_values*.txt"))
    return candidates[0] if candidates else None


def read_d_values(path: Path | None) -> list[int]:
    if path is None or not path.exists():
        return []
    values: list[int] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            try:
                values.append(int(line))
            except ValueError:
                pass
    return values


def run_dirs(root: Path) -> list[Path]:
    runs = root / "runs"
    if not runs.exists():
        return []
    return sorted([p for p in runs.iterdir() if p.is_dir() and p.name.startswith("D")])


def d_from_run_dir(path: Path) -> int | None:
    stem = path.name.split("_", 1)[0]
    if not stem.startswith("D"):
        return None
    try:
        return int(stem[1:])
    except ValueError:
        return None


def completed_run_dirs(root: Path) -> list[Path]:
    return [p for p in run_dirs(root) if (p / "parsed_call_count.txt").exists() or (p / "parsed_calls.tsv").exists()]


def count_task_status(root: Path) -> int:
    count = 0
    for status in root.glob("task_outputs/task_*/run_status.tsv"):
        try:
            with status.open() as handle:
                count += sum(1 for line in handle if line.strip() and not line.startswith("D\t"))
        except OSError:
            pass
    return count


def classify_file(path: Path) -> str:
    name = path.name
    if name.startswith("dw_irf_alignin_candidates"):
        return "active_alignin_candidates"
    if name.startswith("dw_irf_alignout_calls"):
        return "active_alignout_calls"
    if name.endswith(".mmap"):
        return "shared_mmap"
    if name == "parsed_calls.tsv":
        return "compact_parsed_calls"
    if name == "adaptive_chain_stats.tsv":
        return "adaptive_chain_stats"
    if name == "shared_ir_cache_stats.tsv":
        return "shared_cache_stats"
    if name.endswith(".json"):
        return "metadata_json"
    if name.endswith(".txt") or name.endswith(".log"):
        return "logs_text"
    if name.endswith(".tsv"):
        return "other_tsv"
    return "other"


def size_by_category(root: Path) -> Counter[str]:
    sizes: Counter[str] = Counter()
    if not root.exists():
        return sizes
    for base, _, files in os.walk(root):
        for name in files:
            path = Path(base) / name
            try:
                sizes[classify_file(path)] += path.stat().st_size
            except OSError:
                pass
    return sizes


def largest_files(root: Path, limit: int) -> list[tuple[int, Path]]:
    rows: list[tuple[int, Path]] = []
    if not root.exists():
        return rows
    for base, _, files in os.walk(root):
        for name in files:
            path = Path(base) / name
            try:
                rows.append((path.stat().st_size, path))
            except OSError:
                pass
    return sorted(rows, reverse=True)[:limit]


def parsed_call_paths(root: Path) -> Iterable[Path]:
    aggregate = root / "task_outputs"
    if aggregate.exists():
        yield from sorted(aggregate.glob("task_*/parsed_calls.tsv"))
    runs = root / "runs"
    if runs.exists():
        yield from sorted(runs.glob("D*_W*/parsed_calls.tsv"))
    post = root / "post_alignout_filter"
    for name in ("contained_filtered_calls.tsv", "arm_filtered_calls.tsv", "deduplicated_calls.tsv"):
        path = post / name
        if path.exists():
            yield path


def as_float(value: str | None) -> float | None:
    if value in (None, "", "NA"):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def percentile(values: list[float], pct: float) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    idx = min(len(ordered) - 1, max(0, round((pct / 100.0) * (len(ordered) - 1))))
    return ordered[idx]


def summarize_values(values: list[float]) -> dict[str, float | int | None]:
    if not values:
        return {"count": 0, "min": None, "p25": None, "median": None, "p75": None, "max": None}
    return {
        "count": len(values),
        "min": min(values),
        "p25": percentile(values, 25),
        "median": stats.median(values),
        "p75": percentile(values, 75),
        "max": max(values),
    }


def compact_distributions(root: Path, max_rows: int, include_sources: bool) -> dict[str, object]:
    arms: list[float] = []
    spacers: list[float] = []
    by_source: Counter[str] = Counter()
    rows_seen = 0
    for path in parsed_call_paths(root):
        try:
            handle = path.open(newline="")
        except OSError:
            continue
        with handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                rows_seen += 1
                if max_rows > 0 and rows_seen > max_rows:
                    result: dict[str, object] = {
                        "rows_seen": rows_seen - 1,
                        "truncated_at_rows": max_rows,
                        "mean_arm_len": summarize_values(arms),
                        "spacer_len": summarize_values(spacers),
                    }
                    if include_sources:
                        result["sources"] = dict(by_source)
                    return result
                arm = as_float(row.get("mean_arm_len") or row.get("min_arm_len"))
                spacer = as_float(row.get("spacer_len"))
                if arm is not None:
                    arms.append(arm)
                if spacer is not None:
                    spacers.append(spacer)
                if include_sources:
                    by_source[str(path.relative_to(root))] += 1
    result = {
        "rows_seen": rows_seen,
        "truncated_at_rows": None,
        "mean_arm_len": summarize_values(arms),
        "spacer_len": summarize_values(spacers),
    }
    if include_sources:
        result["sources"] = dict(by_source)
    return result


def print_table(rows: list[tuple[str, object]]) -> None:
    width = max((len(k) for k, _ in rows), default=0)
    for key, value in rows:
        print(f"{key:<{width}}  {value}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_root", type=Path, help="Chromosome sweep output root, e.g. .../chrY_full_step2000")
    parser.add_argument("--json", type=Path, help="Optional JSON output path")
    parser.add_argument("--largest", type=int, default=10, help="Number of largest files to print")
    parser.add_argument("--max-distribution-rows", type=int, default=0, help="Limit parsed call rows used for distributions; 0 means all")
    parser.add_argument("--include-sources", action="store_true", help="Include per-file parsed_calls.tsv row counts in the distribution block")
    args = parser.parse_args()

    root = args.run_root.resolve()
    d_values_path = find_d_values(root)
    d_values = read_d_values(d_values_path)
    expected = len(d_values)
    complete_dirs = completed_run_dirs(root)
    completed = max(len(complete_dirs), count_task_status(root))
    percent = (100.0 * completed / expected) if expected else None
    completed_ds = sorted(d for d in (d_from_run_dir(p) for p in complete_dirs) if d is not None)
    sizes = size_by_category(root)
    total_size = tree_size(root)
    distribution = compact_distributions(root, args.max_distribution_rows, args.include_sources)

    report = {
        "run_root": str(root),
        "d_values_file": str(d_values_path) if d_values_path else None,
        "expected_d_values": expected,
        "completed_d_values": completed,
        "completion_percent": percent,
        "min_completed_D": completed_ds[0] if completed_ds else None,
        "max_completed_D": completed_ds[-1] if completed_ds else None,
        "total_size_bytes": total_size,
        "size_by_category_bytes": dict(sizes),
        "distribution": distribution,
        "largest_files": [{"size_bytes": n, "path": str(p)} for n, p in largest_files(root, args.largest)],
    }

    print(f"DW-IRF sweep status: {root}")
    print_table(
        [
            ("expected_d_values", expected or "unknown"),
            ("completed_d_values", completed),
            ("completion_percent", f"{percent:.3f}%" if percent is not None else "unknown"),
            ("completed_D_range", f"{completed_ds[0]}..{completed_ds[-1]}" if completed_ds else "none"),
            ("total_output_size", human_bytes(total_size)),
        ]
    )
    print("\nSize by category:")
    for category, n in sorted(sizes.items(), key=lambda kv: kv[1], reverse=True):
        print(f"{category}\t{human_bytes(n)}\t{n}")
    print("\nCompact call distribution:")
    print(json.dumps(distribution, indent=2, sort_keys=True))
    if args.largest > 0:
        print("\nLargest files:")
        for n, path in largest_files(root, args.largest):
            print(f"{human_bytes(n)}\t{path}")

    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        print(f"\nWrote JSON: {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
