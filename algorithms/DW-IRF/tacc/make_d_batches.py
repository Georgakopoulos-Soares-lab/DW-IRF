#!/usr/bin/env python3
"""Split D values into round-robin batch files for SLURM array tasks."""
from __future__ import annotations

import argparse
import math
from pathlib import Path


def read_ds(path: Path) -> list[int]:
    ds = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            ds.append(int(line))
    return ds


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--d-values", required=True, type=Path)
    p.add_argument("--out-dir", required=True, type=Path)
    p.add_argument("--num-batches", type=int, default=None)
    p.add_argument("--values-per-batch", type=int, default=None)
    p.add_argument("--strategy", choices=("round_robin",), default="round_robin")
    args = p.parse_args()

    ds = read_ds(args.d_values)
    if not ds:
        raise SystemExit(f"No D values found in {args.d_values}")
    if args.num_batches is None:
        if args.values_per_batch is None or args.values_per_batch <= 0:
            raise SystemExit("Provide --num-batches or positive --values-per-batch")
        args.num_batches = math.ceil(len(ds) / args.values_per_batch)
    if args.num_batches <= 0:
        raise SystemExit("--num-batches must be positive")

    batches = [[] for _ in range(args.num_batches)]
    for i, d in enumerate(sorted(ds)):
        batches[i % args.num_batches].append(d)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    manifest_lines = ["batch_index\tpath\tn_values\tmin_D\tmax_D\n"]
    for idx, values in enumerate(batches):
        path = args.out_dir / f"batch_{idx:03d}.txt"
        path.write_text("".join(f"{d}\n" for d in values))
        manifest_lines.append(
            f"{idx}\t{path}\t{len(values)}\t{min(values) if values else 'NA'}\t{max(values) if values else 'NA'}\n"
        )
    manifest = args.out_dir / "batch_manifest.tsv"
    manifest.write_text("".join(manifest_lines))
    print(f"Wrote {len(batches)} batch files to {args.out_dir}")
    print(f"Manifest: {manifest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
