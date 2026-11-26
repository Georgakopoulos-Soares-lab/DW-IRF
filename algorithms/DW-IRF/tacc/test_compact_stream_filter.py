#!/usr/bin/env python3
"""Equivalence tests for the scalable compact containment engine."""
from __future__ import annotations

import csv
import random
import tempfile
from pathlib import Path

from compact_stream_filter_existing import FIELDS, TMP_FIELDS, stream_containment


def make_row(
    idx: int,
    ls: int,
    le: int,
    rs: int,
    re: int,
    score: float,
    orientation: str = "+/-",
) -> list[str]:
    left_len = le - ls
    right_len = re - rs
    min_arm = min(left_len, right_len)
    mean_arm = (left_len + right_len) / 2
    spacer = rs - le
    values = {
        "raw_call_id": f"call_{idx}",
        "D": str(spacer + left_len + right_len),
        "W": "1200",
        "interval_size": "1200",
        "chrom": "chrTest",
        "left_start": str(ls),
        "left_end": str(le),
        "right_start": str(rs),
        "right_end": str(re),
        "arm_len_left": str(left_len),
        "arm_len_right": str(right_len),
        "min_arm_len": str(min_arm),
        "mean_arm_len": str(mean_arm),
        "spacer_len": str(spacer),
        "identity": "99.0",
        "indel_pct": "0.0",
        "score": str(score),
        "orientation": orientation,
        "source_run": "synthetic",
        "source_line_id": str(idx),
        "total_arm_len": str(left_len + right_len),
        "input_index": str(idx),
    }
    return [values[field] for field in TMP_FIELDS]


def rank_key(row: list[str]) -> tuple[float, float, int, int]:
    return (-int(row[11]), -float(row[16]), -int(row[20]), int(row[21]))


def read_ids(path: Path) -> set[str]:
    with path.open(newline="") as handle:
        return {row["raw_call_id"] for row in csv.DictReader(handle, delimiter="\t")}


def assert_removed_containers_are_valid(path: Path, calls: dict[str, list[str]], tolerance: int) -> None:
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            call = calls[row["raw_call_id"]]
            container = calls[row["contained_in_call_id"]]
            assert call[17] == container[17]
            assert int(container[5]) <= int(call[5]) + tolerance
            assert int(container[6]) >= int(call[6]) - tolerance
            assert int(container[7]) <= int(call[7]) + tolerance
            assert int(container[8]) >= int(call[8]) - tolerance


def synthetic_calls() -> list[list[str]]:
    rng = random.Random(20260930)
    rows = [
        make_row(1, 100, 300, 1000, 1200, 30),
        make_row(2, 120, 280, 1020, 1180, 20),
        make_row(3, 120, 280, 900, 980, 20),
        make_row(4, 120, 280, 1020, 1180, 20, "opposite"),
    ]
    idx = len(rows) + 1
    for _ in range(2500):
        ls = rng.randrange(0, 20_000_000)
        left_len = rng.randrange(1000, 150_000)
        spacer = rng.randrange(0, 5_000_000)
        right_len = rng.randrange(1000, 150_000)
        le = ls + left_len
        rs = le + spacer
        re = rs + right_len
        orientation = "+/-" if rng.random() < 0.9 else "opposite"
        rows.append(make_row(idx, ls, le, rs, re, rng.randrange(1, 5000), orientation))
        idx += 1
        if rng.random() < 0.35 and min(left_len, right_len) > 1200:
            inset_left = rng.randrange(0, min(500, left_len - 1000) + 1)
            inset_right = rng.randrange(0, min(500, right_len - 1000) + 1)
            rows.append(
                make_row(
                    idx,
                    ls + inset_left,
                    le - inset_left,
                    rs + inset_right,
                    re - inset_right,
                    rng.randrange(1, 5000),
                    orientation,
                )
            )
            idx += 1
    rows.sort(key=rank_key)
    return rows


def compare_engines(tolerance: int) -> None:
    rows = synthetic_calls()
    calls = {row[0]: row for row in rows}
    with tempfile.TemporaryDirectory() as tmp_name:
        tmp = Path(tmp_name)
        ranked = tmp / "ranked.tsv"
        with ranked.open("w", newline="") as handle:
            csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)

        outputs: dict[str, tuple[Path, Path]] = {}
        for engine in ("legacy-bin", "rtree"):
            kept = tmp / f"{engine}.kept.tsv"
            removed = tmp / f"{engine}.removed.tsv"
            stream_containment(ranked, kept, removed, 100_000, tolerance, 0, engine)
            outputs[engine] = (kept, removed)

        legacy_kept, legacy_removed = outputs["legacy-bin"]
        rtree_kept, rtree_removed = outputs["rtree"]
        assert read_ids(legacy_kept) == read_ids(rtree_kept)
        assert read_ids(legacy_removed) == read_ids(rtree_removed)
        assert_removed_containers_are_valid(rtree_removed, calls, tolerance)


def main() -> None:
    compare_engines(0)
    compare_engines(100)
    print("compact stream containment engines are equivalent")


if __name__ == "__main__":
    main()
