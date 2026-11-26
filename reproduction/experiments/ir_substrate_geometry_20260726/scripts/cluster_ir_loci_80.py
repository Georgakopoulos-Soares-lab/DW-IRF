#!/usr/bin/env python3
"""Collapse redundant IR calls into 80% reciprocal-overlap loci.

The representative is selected greedily by descending score, then descending arm
length. A non-representative call is collapsed only when both its left arm and
right arm reciprocally overlap an already kept representative by at least the
requested threshold.
"""

from __future__ import annotations

import argparse
import gzip
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


EXP = Path(__file__).resolve().parents[1]
DEFAULT_IN = EXP / "results/by_chrom"
DEFAULT_OUT = EXP / "results/loci_80"
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

COORD_COLS = [
    "ir_id",
    "left_start",
    "left_end",
    "right_start",
    "right_end",
    "arm_len_left",
    "arm_len_right",
    "mean_arm_len",
    "score",
]


def reciprocal_overlap_ok(a_start: int, a_end: int, b_start: int, b_end: int, threshold: float) -> bool:
    overlap = min(a_end, b_end) - max(a_start, b_start)
    if overlap <= 0:
        return False
    a_len = a_end - a_start
    b_len = b_end - b_start
    return overlap >= threshold * a_len and overlap >= threshold * b_len


def find_matching_rep(
    left_start: int,
    left_end: int,
    right_start: int,
    right_end: int,
    arm_len_left: int,
    rep_arrays: dict[str, list],
    bin_index: dict[tuple[int, int], list[int]],
    bin_size: int,
    threshold: float,
) -> int | None:
    if not rep_arrays["ir_id"]:
        return None

    left_center = (left_start + left_end) // 2
    right_center = (right_start + right_end) // 2
    arm_len_right = right_end - right_start
    left_window = max(bin_size, int(np.ceil(0.25 * arm_len_left)))
    right_window = max(bin_size, int(np.ceil(0.25 * arm_len_right)))
    first_left_bin = (left_center - left_window) // bin_size
    last_left_bin = (left_center + left_window) // bin_size
    first_right_bin = (right_center - right_window) // bin_size
    last_right_bin = (right_center + right_window) // bin_size

    seen: set[int] = set()
    for left_bin in range(first_left_bin, last_left_bin + 1):
        for right_bin in range(first_right_bin, last_right_bin + 1):
            for rep_i in bin_index.get((left_bin, right_bin), ()):
                if rep_i in seen:
                    continue
                seen.add(rep_i)
                if not reciprocal_overlap_ok(
                    left_start,
                    left_end,
                    rep_arrays["left_start"][rep_i],
                    rep_arrays["left_end"][rep_i],
                    threshold,
                ):
                    continue
                if not reciprocal_overlap_ok(
                    right_start,
                    right_end,
                    rep_arrays["right_start"][rep_i],
                    rep_arrays["right_end"][rep_i],
                    threshold,
                ):
                    continue
                return rep_i
    return None


def cluster_chrom(path: Path, out_dir: Path, threshold: float, bin_size: int) -> dict[str, int | str]:
    chrom = path.name.split(".")[0]
    df = pd.read_csv(path, sep="\t")
    if df.empty:
        return {"chrom": chrom, "input_calls": 0, "representative_loci": 0, "collapsed_calls": 0}

    for col in ["left_start", "left_end", "right_start", "right_end", "score", "mean_arm_len"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=COORD_COLS)
    # The summary coordinates are 1-based inclusive; convert to half-open only for
    # overlap arithmetic. Keep original coordinates in the output.
    df["_left_start0"] = df["left_start"].astype(np.int64) - 1
    df["_left_end0"] = df["left_end"].astype(np.int64)
    df["_right_start0"] = df["right_start"].astype(np.int64) - 1
    df["_right_end0"] = df["right_end"].astype(np.int64)
    df["_arm_len_left0"] = df["_left_end0"] - df["_left_start0"]
    df["_arm_len_right0"] = df["_right_end0"] - df["_right_start0"]
    order = df.sort_values(["score", "mean_arm_len"], ascending=[False, False]).index

    rep_arrays: dict[str, list] = {
        "ir_id": [],
        "left_start": [],
        "left_end": [],
        "right_start": [],
        "right_end": [],
    }
    rep_df_indices: list[int] = []
    cluster_sizes: list[int] = []
    bin_index: dict[tuple[int, int], list[int]] = defaultdict(list)

    for idx in order:
        row = df.loc[idx]
        left_start = int(row["_left_start0"])
        left_end = int(row["_left_end0"])
        right_start = int(row["_right_start0"])
        right_end = int(row["_right_end0"])
        match_i = find_matching_rep(
            left_start=left_start,
            left_end=left_end,
            right_start=right_start,
            right_end=right_end,
            arm_len_left=int(row["_arm_len_left0"]),
            rep_arrays=rep_arrays,
            bin_index=bin_index,
            bin_size=bin_size,
            threshold=threshold,
        )
        if match_i is not None:
            cluster_sizes[match_i] += 1
            continue

        rep_i = len(rep_df_indices)
        rep_df_indices.append(idx)
        cluster_sizes.append(1)
        rep_arrays["ir_id"].append(row["ir_id"])
        rep_arrays["left_start"].append(left_start)
        rep_arrays["left_end"].append(left_end)
        rep_arrays["right_start"].append(right_start)
        rep_arrays["right_end"].append(right_end)
        left_center = (left_start + left_end) // 2
        right_center = (right_start + right_end) // 2
        bin_index[(left_center // bin_size, right_center // bin_size)].append(rep_i)

    reps = df.loc[rep_df_indices].drop(
        columns=[
            "_left_start0",
            "_left_end0",
            "_right_start0",
            "_right_end0",
            "_arm_len_left0",
            "_arm_len_right0",
        ]
    )
    reps.insert(reps.columns.get_loc("ir_id") + 1, "locus80_cluster_size", cluster_sizes)
    reps = reps.sort_values(["chrom", "left_start", "right_start", "score"], ascending=[True, True, True, False])

    rep_out = out_dir / "representatives_by_chrom" / f"{chrom}.locus80_representatives.tsv.gz"
    rep_out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(rep_out, "wt") as handle:
        reps.to_csv(handle, sep="\t", index=False)

    return {
        "chrom": chrom,
        "input_calls": int(len(df)),
        "representative_loci": int(len(reps)),
        "collapsed_calls": int(len(df) - len(reps)),
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=DEFAULT_IN)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--threshold", type=float, default=0.80)
    parser.add_argument("--bin-size", type=int, default=10_000)
    parser.add_argument("--chroms", nargs="*", default=CHROMS)
    args = parser.parse_args()

    rows = []
    for chrom in args.chroms:
        path = args.input_dir / f"{chrom}.ir_substrate_summary.tsv.gz"
        if not path.exists():
            print(f"skip missing {chrom}: {path}")
            continue
        print(f"cluster {chrom}", flush=True)
        rows.append(cluster_chrom(path, args.out_dir, args.threshold, args.bin_size))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out_dir / "locus80_collapse_summary.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
