#!/usr/bin/env python3
"""Analyze ALIGNOUT call time by downstream outcome for one DW-IRF run."""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


def as_int(value: str | None, default: int = 0) -> int:
    try:
        if value in (None, "", "NA"):
            return default
        return int(float(value))
    except ValueError:
        return default


def as_float(value: str | None, default: float = 0.0) -> float:
    try:
        if value in (None, "", "NA"):
            return default
        return float(value)
    except ValueError:
        return default


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="", errors="replace") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def call_key(row: dict[str, str]) -> tuple[int, int, int, int]:
    return (
        as_int(row.get("left_start")),
        as_int(row.get("left_end")),
        as_int(row.get("right_start")),
        as_int(row.get("right_end")),
    )


def alignout_key(row: dict[str, str]) -> tuple[int, int, int, int]:
    return (
        as_int(row.get("left_start")),
        as_int(row.get("left_end")),
        as_int(row.get("right_start")),
        as_int(row.get("right_end")),
    )


def candidate_join_key(row: dict[str, str]) -> tuple[int, int]:
    return (
        as_int(row.get("scan_i") or row.get("i")),
        as_int(row.get("center2")),
    )


def build_candidate_index(path: Path) -> dict[tuple[int, int], dict[str, str]]:
    candidates = read_tsv(path)
    index: dict[tuple[int, int], dict[str, str]] = {}
    for row in candidates:
        if as_int(row.get("ALIGNOUT_attempted")) != 1:
            continue
        key = candidate_join_key(row)
        # Keep the first row for deterministic output; duplicate join keys are
        # unusual and have the same rough scan attribution for this diagnostic.
        index.setdefault(key, row)
    return index


def overlap(a0: int, a1: int, b0: int, b1: int) -> int:
    return max(0, min(a1, b1) - max(a0, b0) + 1)


def both_arm_overlap_fraction(a: dict[str, object], b: dict[str, object]) -> float:
    als = int(a["left_start"]); ale = int(a["left_end"])
    ars = int(a["right_start"]); are = int(a["right_end"])
    bls = int(b["left_start"]); ble = int(b["left_end"])
    brs = int(b["right_start"]); bre = int(b["right_end"])
    left_min = max(1, min(ale - als + 1, ble - bls + 1))
    right_min = max(1, min(are - ars + 1, bre - brs + 1))
    return min(overlap(als, ale, bls, ble) / left_min, overlap(ars, are, brs, bre) / right_min)


def percentile(values: list[float], pct: float) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    idx = math.ceil((pct / 100.0) * len(ordered)) - 1
    idx = min(len(ordered) - 1, max(0, idx))
    return ordered[idx]


def cluster_calls(rows: list[dict[str, object]], threshold: float) -> list[int]:
    reps: list[dict[str, object]] = []
    cluster_ids: list[int] = []
    for row in rows:
        assigned = None
        for idx, rep in enumerate(reps):
            if both_arm_overlap_fraction(row, rep) >= threshold:
                assigned = idx
                break
        if assigned is None:
            assigned = len(reps)
            reps.append(row)
        cluster_ids.append(assigned)
    return cluster_ids


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True, type=Path)
    parser.add_argument("--filter-dir", required=True, type=Path)
    parser.add_argument("--D", required=True, type=int)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--min-arm", type=int, default=1000)
    parser.add_argument("--cluster-threshold", type=float, default=0.90)
    parser.add_argument("--out-dir", required=True, type=Path)
    args = parser.parse_args()

    alignout = read_tsv(args.run_dir / f"dw_irf_alignout_calls_D{args.D}.tsv")
    alignin_candidates = build_candidate_index(args.run_dir / "dw_irf_alignin_candidates.tsv")
    parsed = read_tsv(args.run_dir / "parsed_calls.tsv")
    kept = read_tsv(args.filter_dir / "tables" / f"all_arm{args.min_arm}_contained_filtered_compact.tsv")
    removed = read_tsv(args.filter_dir / "tables" / "contained_removed_calls_compact.tsv")

    parsed_by_key = Counter(call_key(row) for row in parsed)
    kept_by_key = Counter(call_key(row) for row in kept)
    removed_by_key = Counter(call_key(row) for row in removed)

    detail_rows: list[dict[str, object]] = []
    produced_rows: list[dict[str, object]] = []
    outcome_time: Counter[str] = Counter()
    outcome_count: Counter[str] = Counter()
    final_locus_counts: Counter[tuple[int, int, int, int]] = Counter()
    candidate_join_hits = 0

    for row in alignout:
        candidate = alignin_candidates.get(candidate_join_key(row), {})
        if candidate:
            candidate_join_hits += 1
        alignout_scan_i = as_int(row.get("i"), default=-1)
        candidate_scan_i = as_int(candidate.get("scan_i"), default=-1) if candidate else -1
        candidate_previous_tuple_end = as_int(candidate.get("previous_tuple_end"), default=-1) if candidate else -1
        rough_rightmost_scan_position = (
            max(candidate_scan_i, candidate_previous_tuple_end)
            if candidate
            else alignout_scan_i
        )
        produced = as_int(row.get("produced_output")) == 1
        t = as_float(row.get("alignout_time_sec"))
        key = alignout_key(row)
        arm = as_int(row.get("arm_length"))
        if not produced:
            outcome = "other_non_final"
        elif arm < args.min_arm:
            outcome = "sub_min_arm_strict_anchor"
        elif kept_by_key.get(key, 0) > 0:
            outcome = "final_report_retained"
            kept_by_key[key] -= 1
            final_locus_counts[key] += 1
        elif removed_by_key.get(key, 0) > 0:
            outcome = "min_arm_report_later_removed_by_containment"
            removed_by_key[key] -= 1
        elif parsed_by_key.get(key, 0) > 0:
            outcome = "duplicate_exact_removed_before_containment"
            parsed_by_key[key] -= 1
        else:
            outcome = "produced_min_arm_report_not_matched_to_filter_outputs"
        outcome_count[outcome] += 1
        outcome_time[outcome] += t
        detail = {
            "chrom": args.chrom,
            "D": args.D,
            "call_id": row.get("call_id", ""),
            "candidate_id": candidate.get("candidate_id", ""),
            "outcome": outcome,
            "alignout_time_sec": f"{t:.9f}",
            "center": row.get("center2", ""),
            "scan_i": row.get("i", ""),
            "candidate_scan_i": candidate.get("scan_i", ""),
            "candidate_previous_tuple_end": candidate.get("previous_tuple_end", ""),
            "rough_rightmost_scan_position": rough_rightmost_scan_position if rough_rightmost_scan_position >= 0 else "",
            "candidate_distance": candidate.get("distance", ""),
            "candidate_delta": candidate.get("delta", ""),
            "candidate_ALIGNIN_time_sec": candidate.get("ALIGNIN_time_sec", ""),
            "left_start": row.get("left_start", ""),
            "left_end": row.get("left_end", ""),
            "right_start": row.get("right_start", ""),
            "right_end": row.get("right_end", ""),
            "arm_length": row.get("arm_length", ""),
            "spacer_length": row.get("spacer_length", ""),
            "score": row.get("score", ""),
            "stop_reason": row.get("ALIGNOUT_stop_reason", ""),
            "hit_row_limit": row.get("ALIGNOUT_hit_row_limit", ""),
            "final_row_index": row.get("ALIGNOUT_final_row_index", ""),
            "final_maxrowscore": row.get("ALIGNOUT_final_maxrowscore", ""),
            "max_score_seen": row.get("ALIGNOUT_max_score_seen", ""),
        }
        detail_rows.append(detail)
        if produced and arm >= args.min_arm:
            produced_rows.append({**detail, **{k: as_int(detail[k]) for k in ("left_start", "left_end", "right_start", "right_end")}})

    times = [as_float(row["alignout_time_sec"]) for row in detail_rows]
    total_time = sum(times)
    summary_rows: list[dict[str, object]] = []
    for outcome in sorted(outcome_count):
        sec = outcome_time[outcome]
        summary_rows.append(
            {
                "chrom": args.chrom,
                "D": args.D,
                "outcome": outcome,
                "calls": outcome_count[outcome],
                "alignout_seconds": f"{sec:.9f}",
                "alignout_time_pct": f"{(100.0 * sec / total_time) if total_time else 0.0:.3f}",
                "call_pct": f"{(100.0 * outcome_count[outcome] / len(detail_rows)) if detail_rows else 0.0:.3f}",
            }
        )

    cluster_ids = cluster_calls(produced_rows, args.cluster_threshold)
    cluster_counts: Counter[int] = Counter(cluster_ids)
    for row, cluster_id in zip(produced_rows, cluster_ids):
        row["cluster_id"] = cluster_id
        row["cluster_size"] = cluster_counts[cluster_id]

    slowest = [dict(row) for row in sorted(detail_rows, key=lambda r: as_float(str(r["alignout_time_sec"])), reverse=True)[:50]]
    for rank, row in enumerate(slowest, 1):
        row["slow_rank"] = rank

    cluster_summary = [
        {
            "chrom": args.chrom,
            "D": args.D,
            "cluster_id": cluster_id,
            "calls": count,
        }
        for cluster_id, count in sorted(cluster_counts.items(), key=lambda item: (-item[1], item[0]))
    ]

    metrics = {
        "chrom": args.chrom,
        "D": args.D,
        "alignout_calls": len(detail_rows),
        "alignout_time_total_sec": total_time,
        "alignout_time_p50_sec": percentile(times, 50),
        "alignout_time_p90_sec": percentile(times, 90),
        "alignout_time_p99_sec": percentile(times, 99),
        "alignout_time_max_sec": percentile(times, 100),
        "produced_min_arm_calls": len(produced_rows),
        "retained_final_reports": sum(1 for r in detail_rows if r["outcome"] == "final_report_retained"),
        "contained_removed_reports": sum(1 for r in detail_rows if r["outcome"] == "min_arm_report_later_removed_by_containment"),
        "unique_within_D_clusters_90pct_both_arm": len(cluster_counts),
        "largest_within_D_cluster_calls": max(cluster_counts.values()) if cluster_counts else 0,
        "cross_D_redundancy": "not_applicable_single_D_run",
        "expensive_nonretained_calls_top50": sum(1 for row in slowest if row["outcome"] != "final_report_retained"),
        "alignout_candidate_join_hits": candidate_join_hits,
        "alignout_candidate_join_fraction": (candidate_join_hits / len(detail_rows)) if detail_rows else 0.0,
    }

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.out_dir / f"{args.chrom}_D{args.D}_alignout_outcome_summary.tsv", summary_rows, list(summary_rows[0]) if summary_rows else [])
    write_tsv(args.out_dir / f"{args.chrom}_D{args.D}_top50_slowest_alignout.tsv", slowest, list(slowest[0]) if slowest else [])
    write_tsv(args.out_dir / f"{args.chrom}_D{args.D}_alignout_call_details.tsv", detail_rows, list(detail_rows[0]) if detail_rows else [])
    write_tsv(args.out_dir / f"{args.chrom}_D{args.D}_alignout_cluster_summary.tsv", cluster_summary, list(cluster_summary[0]) if cluster_summary else ["chrom", "D", "cluster_id", "calls"])
    (args.out_dir / f"{args.chrom}_D{args.D}_alignout_metrics.json").write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
