#!/usr/bin/env python3
"""Prepare one cross-species DW-IRF array manifest split into Slurm-sized chunks."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def parse_species_filter(value: str) -> set[str] | None:
    items = {item.strip() for item in value.replace(",", " ").split() if item.strip()}
    return items or None


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w") as handle:
        handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[field]) for field in fields) + "\n")


def partition_d_values(
    d_values: list[int], n_batches: int, strategy: str
) -> list[list[int]]:
    if strategy == "round_robin":
        buckets: list[list[int]] = [[] for _ in range(n_batches)]
        for index, d_value in enumerate(d_values):
            buckets[index % n_batches].append(d_value)
        return buckets

    base_size, remainder = divmod(len(d_values), n_batches)
    buckets = []
    start = 0
    for batch_index in range(n_batches):
        size = base_size + (1 if batch_index < remainder else 0)
        buckets.append(d_values[start : start + size])
        start += size
    if start != len(d_values):
        raise RuntimeError("contiguous D partition did not consume every value")
    return buckets


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nuclear-tsv", required=True, type=Path)
    parser.add_argument("--data-root", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--d-step", type=int, default=2000)
    parser.add_argument("--num-batches-per-chrom", type=int, default=256)
    parser.add_argument(
        "--batch-strategy",
        choices=("contiguous", "round_robin"),
        default="contiguous",
        help="Partition adjacent D-values together by default to preserve shared-cache locality.",
    )
    parser.add_argument("--array-chunk-size", type=int, default=1000)
    parser.add_argument("--species-filter", default="")
    args = parser.parse_args()

    if args.d_step <= 0:
        raise SystemExit("--d-step must be positive")
    if args.num_batches_per_chrom <= 0:
        raise SystemExit("--num-batches-per-chrom must be positive")
    if args.array_chunk_size <= 0 or args.array_chunk_size > 1000:
        raise SystemExit("--array-chunk-size must be in 1..1000 for Vista MaxArraySize=1001")

    species_filter = parse_species_filter(args.species_filter)
    with args.nuclear_tsv.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if species_filter:
        rows = [row for row in rows if row["species"] in species_filter or row["assembly_version"] in species_filter]
    if not rows:
        raise SystemExit("no chromosome rows selected")

    args.output_root.mkdir(parents=True, exist_ok=True)
    plan_root = args.output_root / "production_plan"
    batch_root = plan_root / "d_batches"
    batch_root.mkdir(parents=True, exist_ok=True)

    manifest_rows: list[dict[str, object]] = []
    chrom_summary: list[dict[str, object]] = []

    for row in rows:
        species = row["species"]
        chrom = row["chromosome"]
        species_output = args.output_root / species
        chrom_fasta_dir = args.data_root / species / "chromosomes"
        chrom_fasta = chrom_fasta_dir / f"{chrom}.fa"
        if not chrom_fasta.exists():
            raise SystemExit(f"missing chromosome FASTA: {chrom_fasta}")

        length = int(row["chromosome_length"])
        d_values = list(range(0, length, args.d_step))
        n_batches = min(args.num_batches_per_chrom, len(d_values))
        buckets = partition_d_values(d_values, n_batches, args.batch_strategy)

        chrom_dir = species_output / "dup_cache_only" / chrom
        chrom_dir.mkdir(parents=True, exist_ok=True)
        d_values_path = chrom_dir / f"d_values_step{args.d_step}.txt"
        d_values_path.write_text("".join(f"{value}\n" for value in d_values))

        chrom_batch_dir = batch_root / species / chrom
        chrom_batch_dir.mkdir(parents=True, exist_ok=True)
        for batch_index, values in enumerate(buckets):
            batch_path = chrom_batch_dir / f"batch_{batch_index:04d}.txt"
            batch_path.write_text("".join(f"{value}\n" for value in values))
            manifest_rows.append(
                {
                    "task_id": len(manifest_rows),
                    "species": species,
                    "chrom": chrom,
                    "batch_index": batch_index,
                    "batch_file": str(batch_path),
                    "n_d_values": len(values),
                    "output_base": str(species_output),
                    "chrom_fasta_dir": str(chrom_fasta_dir),
                    "chrom_fasta_suffix": ".fa",
                    "d_values_file": str(d_values_path),
                    "batch_strategy": args.batch_strategy,
                }
            )

        chrom_summary.append(
            {
                "species": species,
                "assembly_version": row["assembly_version"],
                "chrom": chrom,
                "chrom_length": length,
                "n_d_values": len(d_values),
                "n_batches": n_batches,
                "min_d_per_batch": min(len(bucket) for bucket in buckets),
                "max_d_per_batch": max(len(bucket) for bucket in buckets),
                "output_dir": str(chrom_dir),
                "batch_strategy": args.batch_strategy,
            }
        )

    manifest = plan_root / "global_task_manifest.tsv"
    write_tsv(manifest, manifest_rows, list(manifest_rows[0]))

    summary_path = plan_root / "per_chrom_task_plan.tsv"
    write_tsv(summary_path, chrom_summary, list(chrom_summary[0]))

    chunks = []
    total_tasks = len(manifest_rows)
    for chunk_index, start in enumerate(range(0, total_tasks, args.array_chunk_size)):
        end = min(total_tasks - 1, start + args.array_chunk_size - 1)
        chunks.append({"chunk_index": chunk_index, "task_start": start, "task_end": end, "array_size": end - start + 1})
    chunks_path = plan_root / "array_chunks.tsv"
    write_tsv(chunks_path, chunks, list(chunks[0]))

    metadata = {
        "manifest": str(manifest),
        "per_chrom_task_plan": str(summary_path),
        "array_chunks": str(chunks_path),
        "total_tasks": total_tasks,
        "array_chunk_count": len(chunks),
        "array_chunk_size": args.array_chunk_size,
        "d_step": args.d_step,
        "num_batches_per_chrom": args.num_batches_per_chrom,
        "batch_strategy": args.batch_strategy,
    }
    (plan_root / "global_chunk_plan.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
