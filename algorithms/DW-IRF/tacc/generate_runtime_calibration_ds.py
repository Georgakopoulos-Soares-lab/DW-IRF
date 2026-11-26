#!/usr/bin/env python3
"""Choose stratified D values from a full DW-IRF D grid for TACC runtime calibration."""
from __future__ import annotations

import argparse
from pathlib import Path

try:
    from generate_d_values import fasta_length
except ImportError:  # pragma: no cover
    from .generate_d_values import fasta_length  # type: ignore


def grid_values(d_min: int, d_max: int, step: int) -> list[int]:
    return list(range(d_min, d_max + 1, step))


def stratified_even(values: list[int], n: int) -> list[int]:
    if n >= len(values):
        return values[:]
    if n <= 0:
        return []
    picked = []
    last_idx = -1
    for i in range(n):
        idx = round(i * (len(values) - 1) / (n - 1)) if n > 1 else 0
        if idx <= last_idx:
            idx = min(last_idx + 1, len(values) - 1)
        picked.append(values[idx])
        last_idx = idx
    return sorted(set(picked))


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", required=True, type=Path)
    p.add_argument("--chrom", default=None)
    p.add_argument("--out", type=Path, default=Path("experiments/chry_arm1k_d_sweep/runtime_calibration_d_values.txt"))
    p.add_argument("--num-samples", type=int, default=200)
    p.add_argument("--mode", choices=("stratified_even",), default="stratified_even")
    p.add_argument("--d-min", type=int, default=0)
    p.add_argument("--d-max", type=int, default=None)
    p.add_argument("--d-step-grid", type=int, default=2000)
    args = p.parse_args()

    n = fasta_length(args.fasta, args.chrom)
    d_max = n - 1 if args.d_max is None else min(args.d_max, n - 1)
    values = grid_values(args.d_min, d_max, args.d_step_grid)
    selected = stratified_even(values, args.num_samples)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("".join(f"{d}\n" for d in selected))
    meta = args.out.with_suffix(args.out.suffix + ".metadata.tsv")
    meta.write_text(
        "key\tvalue\n"
        f"chrom_length\t{n}\n"
        f"d_min\t{args.d_min}\n"
        f"d_max\t{d_max}\n"
        f"d_step_grid\t{args.d_step_grid}\n"
        f"num_total_d_values\t{len(values)}\n"
        f"num_sampled_d_values\t{len(selected)}\n"
        f"output\t{args.out}\n"
    )
    print(f"Selected {len(selected)} of {len(values)} D values")
    print(f"Wrote: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
