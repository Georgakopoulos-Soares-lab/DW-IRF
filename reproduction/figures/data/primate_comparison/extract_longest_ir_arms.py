#!/usr/bin/env python3
"""Extract the two genomic arms of each longest-IR call from chromosome FASTAs."""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path
from typing import TextIO


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--calls", type=Path, required=True)
    parser.add_argument("--primate-data-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--species", action="append")
    parser.add_argument("--human-fasta", type=Path)
    return parser.parse_args()


def open_text(path: Path) -> TextIO:
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def extract_interval(path: Path, chromosome: str, start: int, end: int) -> str:
    """Return a 1-based inclusive interval without loading a chromosome in memory."""
    chunks: list[str] = []
    position = 1
    in_chromosome = False
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if in_chromosome and name != chromosome:
                    break
                in_chromosome = name == chromosome
                position = 1
                continue
            if not in_chromosome:
                continue
            sequence = line.strip()
            line_end = position + len(sequence) - 1
            if line_end >= start and position <= end:
                left = max(start, position) - position
                right = min(end, line_end) - position + 1
                chunks.append(sequence[left:right])
            if line_end >= end:
                break
            position = line_end + 1
    result = "".join(chunks).upper()
    expected = end - start + 1
    if len(result) != expected:
        raise ValueError(
            f"{path}:{chromosome}:{start}-{end}: extracted {len(result)} bp, expected {expected}"
        )
    return result


def write_fasta_record(handle: TextIO, name: str, sequence: str) -> None:
    handle.write(f">{name}\n")
    for offset in range(0, len(sequence), 80):
        handle.write(sequence[offset : offset + 80] + "\n")


def main() -> None:
    args = parse_args()
    selected = set(args.species or [])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    output_open = gzip.open if args.output.suffix == ".gz" else open
    with args.calls.open() as calls, output_open(args.output, "wt") as output:
        for row in csv.DictReader(calls, delimiter="\t"):
            species = row["species"]
            if selected and species not in selected:
                continue
            chromosome = row["chromosome"]
            if species == "human":
                if args.human_fasta is None:
                    continue
                fasta = args.human_fasta
            else:
                fasta = args.primate_data_root / species / "chromosomes" / f"{chromosome}.fa"
            for side in ("left", "right"):
                start = int(row[f"{side}_start"])
                end = int(row[f"{side}_end"])
                sequence = extract_interval(fasta, chromosome, start, end)
                name = (
                    f"{species}|{row['assembly']}|{chromosome}|{side}|"
                    f"{start}-{end}"
                )
                write_fasta_record(output, name, sequence)


if __name__ == "__main__":
    main()
