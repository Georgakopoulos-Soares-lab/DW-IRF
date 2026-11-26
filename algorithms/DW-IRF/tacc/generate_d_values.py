#!/usr/bin/env python3
"""Generate full-chromosome DW-IRF D grids from the input FASTA length."""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Optional


def read_fai_length(fasta: Path, chrom: Optional[str]) -> Optional[int]:
    fai = fasta.with_suffix(fasta.suffix + ".fai")
    if not fai.exists():
        return None
    for line in fai.read_text().splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        if chrom is None or parts[0] == chrom:
            try:
                return int(parts[1])
            except ValueError:
                return None
    return None


def read_fasta_length(fasta: Path, chrom: Optional[str]) -> int:
    wanted = chrom
    current = None
    length = 0
    seen = False
    with fasta.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                current = name
                if wanted is None and not seen:
                    seen = True
                elif wanted is not None and name == wanted:
                    seen = True
                elif seen and (wanted is None or current != wanted):
                    if length > 0:
                        break
                continue
            if seen and (wanted is None or current == wanted):
                length += len(line)
    if length <= 0:
        raise SystemExit(f"Could not determine FASTA length for chrom={chrom!r} from {fasta}")
    return length


def fasta_length(fasta: Path, chrom: Optional[str]) -> int:
    fai_len = read_fai_length(fasta, chrom)
    if fai_len is not None and fai_len > 0:
        return fai_len
    return read_fasta_length(fasta, chrom)


def write_d_values(out: Path, d_min: int, d_max: int, d_step: int) -> int:
    out.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with out.open("w") as handle:
        d = d_min
        while d <= d_max:
            handle.write(f"{d}\n")
            count += 1
            d += d_step
    return count


def default_test_values(n: int) -> list[int]:
    values = [0, 10000, 100000, 1000000, 2000000, 10000000, 30000000, 60000000]
    return [d for d in values if d <= n - 1]


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", required=True, type=Path)
    p.add_argument("--chrom", default=None)
    p.add_argument("--out", type=Path, default=None, help="Output D-value text file. Defaults to out-dir/d_values_step{d_step}.txt")
    p.add_argument("--out-dir", type=Path, default=Path("experiments/chry_arm1k_d_sweep"))
    p.add_argument("--d-step", type=int, default=2000)
    p.add_argument("--d-min", type=int, default=0)
    p.add_argument("--d-max", type=int, default=None)
    p.add_argument("--w", type=int, default=1200)
    p.add_argument("--interval-size", type=int, default=1200)
    p.add_argument("--write-test-values", action="store_true")
    args = p.parse_args()

    if args.d_step <= 0:
        raise SystemExit("--d-step must be positive")
    n = fasta_length(args.fasta, args.chrom)
    d_max = n - 1 if args.d_max is None else min(args.d_max, n - 1)
    if args.d_min < 0 or args.d_min > d_max:
        raise SystemExit(f"Invalid D bounds: d_min={args.d_min} d_max={d_max}")
    out = args.out or (args.out_dir / f"d_values_step{args.d_step}.txt")
    count = write_d_values(out, args.d_min, d_max, args.d_step)
    meta = args.out_dir / f"d_values_step{args.d_step}.metadata.tsv"
    args.out_dir.mkdir(parents=True, exist_ok=True)
    meta.write_text(
        "key\tvalue\n"
        f"fasta\t{args.fasta}\n"
        f"chrom\t{args.chrom or 'first_sequence'}\n"
        f"chrom_length\t{n}\n"
        f"d_min\t{args.d_min}\n"
        f"d_max\t{d_max}\n"
        f"d_step\t{args.d_step}\n"
        f"w\t{args.w}\n"
        f"interval_size\t{args.interval_size}\n"
        f"num_d_values\t{count}\n"
        f"output\t{out}\n"
    )
    if args.write_test_values:
        test_path = args.out_dir / "test_d_values.txt"
        test_values = default_test_values(n)
        test_path.write_text("".join(f"{d}\n" for d in test_values))
        print(f"Wrote {len(test_values)} test D values to {test_path}")
    print(f"chr length: {n}")
    print(f"D values: {count}")
    print(f"Wrote: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
