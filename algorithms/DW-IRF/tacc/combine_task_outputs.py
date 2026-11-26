#!/usr/bin/env python3
"""Combine inode-safe task-level DW-IRF outputs for one chromosome."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

FORBIDDEN = {
    "raw_line",
    "raw_source_file",
    "sequence",
    "left_sequence",
    "right_sequence",
    "ir_sequence",
}


def combine_tsv(paths: list[Path], output: Path) -> int:
    fieldnames: list[str] | None = None
    count = 0
    with output.open("w", newline="") as out:
        writer = None
        for path in paths:
            with path.open(newline="", errors="replace") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                if reader.fieldnames is None:
                    continue
                lowered = {name.lower() for name in reader.fieldnames}
                if forbidden := FORBIDDEN.intersection(lowered):
                    raise RuntimeError(f"{path} contains forbidden sequence fields: {sorted(forbidden)}")
                if fieldnames is None:
                    fieldnames = reader.fieldnames
                    writer = csv.DictWriter(out, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
                    writer.writeheader()
                elif reader.fieldnames != fieldnames:
                    raise RuntimeError(f"header mismatch in {path}")
                assert writer is not None
                for row in reader:
                    writer.writerow(row)
                    count += 1
        if fieldnames is None:
            raise RuntimeError("no task TSV files found")
    return count


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task-root", required=True, type=Path)
    parser.add_argument("--out-calls", required=True, type=Path)
    parser.add_argument("--out-status", required=True, type=Path)
    parser.add_argument("--summary", required=True, type=Path)
    parser.add_argument(
        "--task-ids-file",
        type=Path,
        help="Optional newline-delimited task-ID allowlist; excludes stale task directories.",
    )
    args = parser.parse_args()

    if args.task_ids_file:
        task_ids = [line.strip() for line in args.task_ids_file.read_text().splitlines() if line.strip()]
        if not task_ids:
            raise SystemExit(f"empty task-ID allowlist: {args.task_ids_file}")
        if len(task_ids) != len(set(task_ids)):
            raise SystemExit(f"duplicate task IDs in allowlist: {args.task_ids_file}")
        call_paths = [args.task_root / f"task_{task_id}" / "parsed_calls.tsv" for task_id in task_ids]
        status_paths = [args.task_root / f"task_{task_id}" / "run_status.tsv" for task_id in task_ids]
        missing = [path for path in [*call_paths, *status_paths] if not path.is_file()]
        if missing:
            preview = ", ".join(str(path) for path in missing[:5])
            raise SystemExit(f"missing {len(missing)} allowlisted task outputs: {preview}")
    else:
        call_paths = sorted(args.task_root.glob("task_*/parsed_calls.tsv"))
        status_paths = sorted(args.task_root.glob("task_*/run_status.tsv"))
    if not call_paths or not status_paths:
        raise SystemExit(f"missing task outputs under {args.task_root}")
    args.out_calls.parent.mkdir(parents=True, exist_ok=True)
    n_calls = combine_tsv(call_paths, args.out_calls)
    n_runs = combine_tsv(status_paths, args.out_status)

    with args.out_status.open(newline="") as handle:
        statuses = list(csv.DictReader(handle, delimiter="\t"))
    failures = [row for row in statuses if int(row["exit_code"]) != 0]
    summary = {
        "task_files": len(call_paths),
        "completed_d_runs": n_runs,
        "failed_d_runs": len(failures),
        "coordinate_calls": n_calls,
        "alignment_sequences_retained": False,
        "per_d_directories_retained": False,
        "failed_d_values": [int(row["D"]) for row in failures],
    }
    args.summary.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
