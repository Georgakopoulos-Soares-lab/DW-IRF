#!/usr/bin/env python3
"""Compare both arms of each genome's longest retained IR."""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import gzip
import itertools
import subprocess
import tempfile
from pathlib import Path
from typing import TextIO


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--all-arm-output", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--minimap2", default="minimap2")
    return parser.parse_args()


def open_text(path: Path) -> TextIO:
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_arms(paths: list[Path]) -> dict[tuple[str, str], tuple[str, str]]:
    records: dict[tuple[str, str], tuple[str, str]] = {}
    for path in paths:
        name = None
        chunks: list[str] = []
        with open_text(path) as handle:
            for line in handle:
                if line.startswith(">"):
                    if name is not None:
                        fields = name.split("|")
                        records[(fields[0], fields[3])] = (name, "".join(chunks))
                    name = line[1:].strip()
                    chunks = []
                else:
                    chunks.append(line.strip())
            if name is not None:
                fields = name.split("|")
                records[(fields[0], fields[3])] = (name, "".join(chunks))
    return records


def write_record(path: Path, name: str, sequence: str) -> None:
    with path.open("w") as handle:
        handle.write(f">{name}\n")
        for offset in range(0, len(sequence), 80):
            handle.write(sequence[offset : offset + 80] + "\n")


def union_bp(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0
    intervals.sort()
    total = 0
    start, end = intervals[0]
    for next_start, next_end in intervals[1:]:
        if next_start <= end:
            end = max(end, next_end)
        else:
            total += end - start
            start, end = next_start, next_end
    return total + end - start


def align_pair(
    minimap2: str,
    query_path: Path,
    target_path: Path,
    query_length: int,
    target_length: int,
) -> dict[str, object]:
    result = subprocess.run(
        [
            minimap2,
            "-x",
            "asm20",
            "-c",
            "--secondary=no",
            "-t",
            "2",
            str(target_path),
            str(query_path),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    alignments = []
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 12:
            continue
        alignments.append(
            {
                "query_start": int(fields[2]),
                "query_end": int(fields[3]),
                "strand": fields[4],
                "target_start": int(fields[7]),
                "target_end": int(fields[8]),
                "matches": int(fields[9]),
                "block_length": int(fields[10]),
                "mapq": int(fields[11]),
            }
        )
    if not alignments:
        return {
            "n_alignments": 0,
            "query_aligned_union_bp": 0,
            "target_aligned_union_bp": 0,
            "query_coverage_fraction": 0.0,
            "target_coverage_fraction": 0.0,
            "reciprocal_coverage_min": 0.0,
            "best_alignment_bp": 0,
            "best_alignment_identity": 0.0,
            "best_alignment_strand": ".",
            "best_alignment_mapq": 0,
        }
    query_union = union_bp(
        [(row["query_start"], row["query_end"]) for row in alignments]
    )
    target_union = union_bp(
        [(row["target_start"], row["target_end"]) for row in alignments]
    )
    best = max(alignments, key=lambda row: (row["block_length"], row["matches"]))
    query_fraction = query_union / query_length
    target_fraction = target_union / target_length
    return {
        "n_alignments": len(alignments),
        "query_aligned_union_bp": query_union,
        "target_aligned_union_bp": target_union,
        "query_coverage_fraction": query_fraction,
        "target_coverage_fraction": target_fraction,
        "reciprocal_coverage_min": min(query_fraction, target_fraction),
        "best_alignment_bp": best["block_length"],
        "best_alignment_identity": best["matches"] / best["block_length"],
        "best_alignment_strand": best["strand"],
        "best_alignment_mapq": best["mapq"],
    }


def main() -> None:
    args = parse_args()
    if args.jobs < 1:
        raise ValueError("--jobs must be at least 1")
    all_records = read_arms(args.fasta)
    if len(all_records) < 4:
        raise ValueError("At least two paired-arm records are required")
    species_order = [
        "human",
        "chimpanzee",
        "bonobo",
        "gorilla",
        "sumatran_orangutan",
        "bornean_orangutan",
        "siamang",
    ]
    species = [
        name
        for name in species_order
        if (name, "left") in all_records and (name, "right") in all_records
    ]
    if len(species) != len(species_order):
        missing = sorted(set(species_order) - set(species))
        raise ValueError(f"Missing paired arms for: {', '.join(missing)}")
    all_rows = []
    with tempfile.TemporaryDirectory(prefix="longest_ir_similarity_") as temp:
        temp_dir = Path(temp)
        paths = {}
        for name in species:
            for side in ("left", "right"):
                header, sequence = all_records[(name, side)]
                path = temp_dir / f"{name}.{side}.fa"
                write_record(path, header, sequence)
                paths[(name, side)] = path

        comparisons = [
            (species_a, species_b, side_a, side_b)
            for species_a, species_b in itertools.combinations(species, 2)
            for side_a in ("left", "right")
            for side_b in ("left", "right")
        ]

        def run_comparison(comparison):
            species_a, species_b, side_a, side_b = comparison
            sequence_a = all_records[(species_a, side_a)][1]
            sequence_b = all_records[(species_b, side_b)][1]
            stats = align_pair(
                args.minimap2,
                paths[(species_a, side_a)],
                paths[(species_b, side_b)],
                len(sequence_a),
                len(sequence_b),
            )
            return {
                "species_a": species_a,
                "species_b": species_b,
                "arm_a": side_a,
                "arm_b": side_b,
                "arm_a_bp": len(sequence_a),
                "arm_b_bp": len(sequence_b),
                **stats,
                "coverage_weighted_identity": (
                    stats["reciprocal_coverage_min"]
                    * stats["best_alignment_identity"]
                ),
            }

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            all_rows = list(pool.map(run_comparison, comparisons))

    order = {name: index for index, name in enumerate(species_order)}
    all_rows.sort(
        key=lambda row: (
            order[row["species_a"]],
            order[row["species_b"]],
            row["arm_a"],
            row["arm_b"],
        )
    )
    best_rows = []
    for species_a, species_b in itertools.combinations(species, 2):
        candidates = [
            row
            for row in all_rows
            if row["species_a"] == species_a and row["species_b"] == species_b
        ]
        best_rows.append(
            max(
                candidates,
                key=lambda row: (
                    row["coverage_weighted_identity"],
                    row["best_alignment_bp"],
                ),
            )
        )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(best_rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(best_rows)
    if args.all_arm_output:
        args.all_arm_output.parent.mkdir(parents=True, exist_ok=True)
        with args.all_arm_output.open("w", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=list(all_rows[0]),
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(all_rows)


if __name__ == "__main__":
    main()
