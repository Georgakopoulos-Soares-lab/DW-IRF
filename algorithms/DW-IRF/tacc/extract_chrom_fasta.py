#!/usr/bin/env python3
"""Extract one chromosome from a T2T/hs1 multi-FASTA into a standalone FASTA."""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def extract_chrom(source: Path, chrom: str, out: Path, line_width: int = 80) -> int:
    out.parent.mkdir(parents=True, exist_ok=True)
    found = False
    seq_parts: list[str] = []
    with open_text(source) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if found and name != chrom:
                    break
                found = name == chrom
                continue
            if found:
                seq_parts.append(line.upper())
    if not seq_parts:
        raise SystemExit(f"Chromosome {chrom!r} not found in {source}")
    seq = "".join(seq_parts)
    with out.open("w") as handle:
        handle.write(f">{chrom} hs1 T2T-CHM13v2.0 extracted\n")
        for i in range(0, len(seq), line_width):
            handle.write(seq[i:i + line_width] + "\n")
    fai = out.with_suffix(out.suffix + ".fai")
    fai.write_text(f"{chrom}\t{len(seq)}\t0\t{line_width}\t{line_width + 1}\n")
    return len(seq)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", required=True, type=Path)
    p.add_argument("--chrom", required=True)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    n = extract_chrom(args.source, args.chrom, args.out)
    print(f"extracted\t{args.chrom}\t{n}\t{args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
