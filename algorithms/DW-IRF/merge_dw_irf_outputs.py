#!/usr/bin/env python3
"""Merge redundant DW-IRF stdout calls into approximate unique loci."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge DW-IRF output rows by center proximity and reciprocal arm overlap.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", required=True, help="DW-IRF stdout/table path.")
    parser.add_argument("--out", required=True, help="Merged loci TSV.")
    parser.add_argument("--call-to-cluster", default=None, help="Optional call-to-cluster TSV.")
    parser.add_argument("--center-tolerance", type=float, default=100.0, help="Center tolerance in bp.")
    parser.add_argument("--reciprocal-overlap", type=float, default=0.8, help="Reciprocal overlap threshold.")
    return parser.parse_args()


def overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def reciprocal_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    ov = overlap(a_start, a_end, b_start, b_end)
    if ov <= 0:
        return False
    a_len = max(1, a_end - a_start)
    b_len = max(1, b_end - b_start)
    return ov, ov / a_len, ov / b_len


class UnionFind:
    def __init__(self, n: int) -> None:
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra = self.find(a)
        rb = self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def read_calls(path: Path) -> list[dict[str, object]]:
    calls: list[dict[str, object]] = []
    with path.open(errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("@"):
                continue
            parts = line.split()
            if len(parts) < 8 or not parts[0].lstrip("-").isdigit():
                continue
            left_start = int(parts[0])
            left_end = int(parts[1])
            right_start = int(parts[3])
            right_end = int(parts[4])
            left_len = left_end - left_start
            right_len = right_end - right_start
            spacer = right_start - left_end if left_end <= right_start else 0
            identity = float(parts[7])
            center = (left_end + right_start) / 2.0
            calls.append({
                "raw_call_id": f"CALL_{len(calls) + 1:06d}",
                "left_start": left_start,
                "left_end": left_end,
                "right_start": right_start,
                "right_end": right_end,
                "left_len": left_len,
                "right_len": right_len,
                "min_arm_len": min(left_len, right_len),
                "mean_arm_len": (left_len + right_len) / 2.0,
                "spacer_len": spacer,
                "identity": identity,
                "center": center,
                "raw_line": line,
            })
    return calls


def should_merge(a: dict[str, object], b: dict[str, object], center_tol: float, reciprocal: float) -> bool:
    if abs(float(a["center"]) - float(b["center"])) > center_tol:
        return False
    left = reciprocal_overlap(int(a["left_start"]), int(a["left_end"]), int(b["left_start"]), int(b["left_end"]))
    right = reciprocal_overlap(int(a["right_start"]), int(a["right_end"]), int(b["right_start"]), int(b["right_end"]))
    left_ok = bool(left) and left[1] >= reciprocal and left[2] >= reciprocal
    right_ok = bool(right) and right[1] >= reciprocal and right[2] >= reciprocal
    return left_ok or right_ok


def representative(indices: list[int], calls: list[dict[str, object]]) -> int:
    return max(indices, key=lambda idx: (int(calls[idx]["min_arm_len"]), float(calls[idx]["identity"]), -int(calls[idx]["left_start"])))


def main() -> int:
    args = parse_args()
    calls = read_calls(Path(args.input))
    uf = UnionFind(len(calls))
    for i in range(len(calls)):
        for j in range(i + 1, len(calls)):
            if should_merge(calls[i], calls[j], args.center_tolerance, args.reciprocal_overlap):
                uf.union(i, j)
    clusters: dict[int, list[int]] = {}
    for i in range(len(calls)):
        clusters.setdefault(uf.find(i), []).append(i)
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "merged_locus_id", "representative_raw_call_id", "n_raw_calls",
        "left_start", "left_end", "right_start", "right_end",
        "min_arm_len", "mean_arm_len", "spacer_len", "identity", "center",
    ]
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for locus_idx, members in enumerate(sorted(clusters.values(), key=lambda xs: min(int(calls[i]["left_start"]) for i in xs)), 1):
            rep = calls[representative(members, calls)]
            writer.writerow({
                "merged_locus_id": f"MERGED_{locus_idx:06d}",
                "representative_raw_call_id": rep["raw_call_id"],
                "n_raw_calls": len(members),
                "left_start": rep["left_start"],
                "left_end": rep["left_end"],
                "right_start": rep["right_start"],
                "right_end": rep["right_end"],
                "min_arm_len": rep["min_arm_len"],
                "mean_arm_len": rep["mean_arm_len"],
                "spacer_len": rep["spacer_len"],
                "identity": rep["identity"],
                "center": rep["center"],
            })
    if args.call_to_cluster:
        mapping_path = Path(args.call_to_cluster)
        mapping_path.parent.mkdir(parents=True, exist_ok=True)
        root_to_id = {root: f"MERGED_{idx:06d}" for idx, root in enumerate(sorted(clusters), 1)}
        with mapping_path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["raw_call_id", "merged_locus_id"], delimiter="\t")
            writer.writeheader()
            for i, call in enumerate(calls):
                writer.writerow({"raw_call_id": call["raw_call_id"], "merged_locus_id": root_to_id[uf.find(i)]})
    print(f"raw_output_count={len(calls)}")
    print(f"merged_unique_locus_count={len(clusters)}")
    print(f"wrote={out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
