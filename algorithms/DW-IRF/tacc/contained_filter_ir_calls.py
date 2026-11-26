#!/usr/bin/env python3
"""Remove only fully contained DW-IRF calls; never merge overlapping calls into unions."""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


@dataclass
class IRCall:
    row: dict[str, str]
    index: int
    call_id: str
    left_start: int
    left_end: int
    right_start: int
    right_end: int
    min_arm_len: int
    score: float
    total_arm_len: int
    orientation: str
    source_key: str


def as_int(row: dict[str, str], names: Iterable[str], default: int = 0) -> int:
    for name in names:
        val = row.get(name)
        if val not in (None, "", "NA"):
            try:
                return int(float(val))
            except ValueError:
                pass
    return default


def as_float(row: dict[str, str], names: Iterable[str], default: float = 0.0) -> float:
    for name in names:
        val = row.get(name)
        if val not in (None, "", "NA"):
            try:
                return float(val)
            except ValueError:
                pass
    return default


def normalize_call(row: dict[str, str], index: int) -> IRCall:
    ls = as_int(row, ("left_start", "start1"))
    le = as_int(row, ("left_end", "end1"))
    rs = as_int(row, ("right_start", "start2"))
    re = as_int(row, ("right_end", "end2"))
    left_len = as_int(row, ("arm_len_left", "left_len"), le - ls)
    right_len = as_int(row, ("arm_len_right", "right_len"), re - rs)
    min_arm = as_int(row, ("min_arm_len",), min(left_len, right_len))
    score = as_float(row, ("score",), 0.0)
    orientation = row.get("orientation") or row.get("strand") or "+/-"
    call_id = row.get("call_id") or row.get("raw_call_id") or f"CALL_{index:08d}"
    source_line_id = row.get("source_line_id", row.get("raw_line_id", index))
    source_key = f"{row.get('source_run','')}:{source_line_id}:{index}"
    return IRCall(
        row=row,
        index=index,
        call_id=call_id,
        left_start=ls,
        left_end=le,
        right_start=rs,
        right_end=re,
        min_arm_len=min_arm,
        score=score,
        total_arm_len=max(0, le - ls) + max(0, re - rs),
        orientation=orientation,
        source_key=source_key,
    )


def contained(a_start: int, a_end: int, b_start: int, b_end: int, tol: int) -> bool:
    return a_start >= b_start - tol and a_end <= b_end + tol


def call_contained_in(a: IRCall, b: IRCall, tol: int) -> bool:
    if a.orientation != b.orientation:
        return False
    return (
        contained(a.left_start, a.left_end, b.left_start, b.left_end, tol)
        and contained(a.right_start, a.right_end, b.right_start, b.right_end, tol)
    )


def rank_key(call: IRCall) -> tuple:
    return (-call.min_arm_len, -call.score, -call.total_arm_len, call.source_key)


def contained_filter(calls: list[IRCall], tolerance: int = 0) -> tuple[list[IRCall], list[tuple[IRCall, IRCall, str]]]:
    kept: list[IRCall] = []
    removed: list[tuple[IRCall, IRCall, str]] = []
    for call in sorted(calls, key=rank_key):
        container = next((k for k in kept if call_contained_in(call, k, tolerance)), None)
        if container is None:
            kept.append(call)
        else:
            removed.append((call, container, "both_arms_contained_in_better_or_equal_call"))
    kept.sort(key=lambda c: c.index)
    removed.sort(key=lambda item: item[0].index)
    return kept, removed


def read_calls(path: Path) -> tuple[list[str], list[IRCall]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"No header in {path}")
        rows = [normalize_call(row, idx + 1) for idx, row in enumerate(reader)]
        return list(reader.fieldnames), rows


def write_kept(path: Path, fieldnames: list[str], kept: list[IRCall]) -> None:
    extras = ["contained_filter_status"]
    out_fields = fieldnames + [f for f in extras if f not in fieldnames]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=out_fields, lineterminator="\n")
        writer.writeheader()
        for call in kept:
            row = dict(call.row)
            row["contained_filter_status"] = "kept"
            writer.writerow(row)


def write_removed(path: Path, fieldnames: list[str], removed: list[tuple[IRCall, IRCall, str]]) -> None:
    extras = ["removed_reason", "contained_in_call_id"]
    out_fields = fieldnames + [f for f in extras if f not in fieldnames]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=out_fields, lineterminator="\n")
        writer.writeheader()
        for call, container, reason in removed:
            row = dict(call.row)
            row["removed_reason"] = reason
            row["contained_in_call_id"] = container.call_id
            writer.writerow(row)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, type=Path)
    p.add_argument("--output-kept", required=True, type=Path)
    p.add_argument("--output-removed", required=True, type=Path)
    p.add_argument("--containment-tolerance-bp", type=int, default=0)
    args = p.parse_args()
    if args.containment_tolerance_bp < 0:
        raise SystemExit("--containment-tolerance-bp must be non-negative")
    fieldnames, calls = read_calls(args.input)
    kept, removed = contained_filter(calls, args.containment_tolerance_bp)
    write_kept(args.output_kept, fieldnames, kept)
    write_removed(args.output_removed, fieldnames, removed)
    print(f"input_calls\t{len(calls)}")
    print(f"kept_calls\t{len(kept)}")
    print(f"removed_contained_calls\t{len(removed)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
