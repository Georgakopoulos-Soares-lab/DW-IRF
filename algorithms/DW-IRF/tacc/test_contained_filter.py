#!/usr/bin/env python3
"""Unit tests for contained-call removal. Run directly with python."""
from __future__ import annotations

from contained_filter_ir_calls import normalize_call, contained_filter


def c(name, ls, le, rs, re, score=10, orient="+/-"):
    left_len = le - ls
    right_len = re - rs
    return normalize_call({
        "raw_call_id": name,
        "left_start": str(ls),
        "left_end": str(le),
        "right_start": str(rs),
        "right_end": str(re),
        "arm_len_left": str(left_len),
        "arm_len_right": str(right_len),
        "min_arm_len": str(min(left_len, right_len)),
        "score": str(score),
        "orientation": orient,
        "source_run": "test",
        "raw_line_id": name,
    }, len(name))


def kept_ids(calls):
    kept, removed = contained_filter(calls)
    return {x.call_id for x in kept}, {x[0].call_id for x in removed}


def test_completely_contained_removed():
    kept, removed = kept_ids([c("A", 120, 180, 1020, 1080), c("B", 100, 200, 1000, 1100)])
    assert kept == {"B"}
    assert removed == {"A"}


def test_partial_overlap_keeps_both():
    kept, removed = kept_ids([c("A", 100, 200, 1000, 1100), c("B", 180, 280, 1080, 1180)])
    assert kept == {"A", "B"}
    assert removed == set()


def test_left_contained_right_not_keeps_both():
    kept, removed = kept_ids([c("A", 120, 180, 900, 980), c("B", 100, 200, 1000, 1100)])
    assert kept == {"A", "B"}
    assert removed == set()


def test_right_contained_left_not_keeps_both():
    kept, removed = kept_ids([c("A", 20, 80, 1020, 1080), c("B", 100, 200, 1000, 1100)])
    assert kept == {"A", "B"}
    assert removed == set()


def test_same_coordinates_keep_better_score():
    kept, removed = kept_ids([c("A", 100, 200, 1000, 1100, score=5), c("B", 100, 200, 1000, 1100, score=10)])
    assert kept == {"B"}
    assert removed == {"A"}


def test_opposite_orientation_not_compared():
    kept, removed = kept_ids([c("A", 120, 180, 1020, 1080, orient="-"), c("B", 100, 200, 1000, 1100, orient="+")])
    assert kept == {"A", "B"}
    assert removed == set()


def test_adjacent_non_overlapping_keeps_both():
    kept, removed = kept_ids([c("A", 100, 200, 1000, 1100), c("B", 200, 300, 1100, 1200)])
    assert kept == {"A", "B"}
    assert removed == set()


def test_overlap_union_case_keeps_both_and_creates_no_union():
    kept, removed = kept_ids([c("A", 1000, 5000, 20000, 24000), c("B", 4000, 9000, 23000, 28000)])
    assert kept == {"A", "B"}
    assert removed == set()


def main():
    tests = [v for k, v in globals().items() if k.startswith("test_")]
    for test in tests:
        test()
    print(f"contained filter tests passed: {len(tests)}")


if __name__ == "__main__":
    main()
