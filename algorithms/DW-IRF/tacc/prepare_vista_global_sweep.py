#!/usr/bin/env python3
"""Build one workload-balanced global chromosome/D-batch manifest."""

from __future__ import annotations

import argparse
import bisect
import csv
import heapq
import json
import math
import re
from pathlib import Path


DEFAULT_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def parse_chroms(value: str | None) -> list[str]:
    if not value:
        return DEFAULT_CHROMS
    chroms = [item.strip() for item in value.replace(",", " ").split() if item.strip()]
    if not chroms:
        raise SystemExit("--chroms was provided but no chromosome names were parsed")
    return chroms


def fasta_length(path: Path) -> int:
    total = 0
    with path.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def calibration_samples(chrom_run_dir: Path) -> list[tuple[int, float]]:
    samples: list[tuple[int, float]] = []
    for metadata in chrom_run_dir.glob("runs/D*_W*/run_metadata.json"):
        match = re.match(r"D(\d+)_W", metadata.parent.name)
        if not match:
            continue
        data = json.loads(metadata.read_text())
        if int(data.get("exit_code", 1)) == 0:
            samples.append((int(match.group(1)), float(data["runtime_seconds"])))
    samples.sort()
    if not samples:
        raise SystemExit(f"no successful per-D calibration metadata in {chrom_run_dir}")
    return samples


def interpolate_runtime(d_value: int, samples: list[tuple[int, float]]) -> float:
    positions = [item[0] for item in samples]
    index = bisect.bisect_left(positions, d_value)
    if index == 0:
        return samples[0][1]
    if index == len(samples):
        return samples[-1][1]
    left_d, left_runtime = samples[index - 1]
    right_d, right_runtime = samples[index]
    if right_d == left_d:
        return max(left_runtime, right_runtime)
    fraction = (d_value - left_d) / (right_d - left_d)
    return left_runtime + fraction * (right_runtime - left_runtime)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calibration-runs", type=Path)
    parser.add_argument("--chrom-fasta-dir", required=True, type=Path)
    parser.add_argument("--chrom-fasta-suffix", default=".hs1.fa")
    parser.add_argument("--out-root", required=True, type=Path)
    parser.add_argument("--d-step", type=int, default=2000)
    parser.add_argument("--run-parallelism", type=int, default=24)
    parser.add_argument("--target-task-hours", type=float, default=4.5)
    parser.add_argument("--minimum-batches", type=int, default=1)
    parser.add_argument(
        "--num-batches-per-chrom",
        type=int,
        default=None,
        help="Use a fixed round-robin D-batch count per chromosome instead of calibration-derived planning.",
    )
    parser.add_argument(
        "--chroms",
        default=None,
        help="Whitespace/comma separated chromosomes to include. Default: chr1..chr22,chrX,chrY.",
    )
    args = parser.parse_args()
    chroms = parse_chroms(args.chroms)

    args.out_root.mkdir(parents=True, exist_ok=True)
    batch_root = args.out_root / "d_batches"
    batch_root.mkdir(exist_ok=True)
    rows: list[dict[str, object]] = []
    estimates: list[dict[str, object]] = []

    for chrom in chroms:
        fasta = args.chrom_fasta_dir / f"{chrom}{args.chrom_fasta_suffix}"
        if not fasta.exists():
            raise SystemExit(f"missing chromosome FASTA: {fasta}")
        length = fasta_length(fasta)
        d_values = list(range(0, length, args.d_step))
        summary: dict[str, object] = {}
        samples: list[tuple[int, float]] = []
        serial_hours: float | None = None
        node_hours: float | None = None
        if args.num_batches_per_chrom is None:
            if args.calibration_runs is None:
                raise SystemExit("--calibration-runs is required unless --num-batches-per-chrom is set")
            summary_path = args.calibration_runs / chrom / "calibration_summary.json"
            if not summary_path.exists():
                raise SystemExit(f"missing calibration summary: {summary_path}")
            summary = json.loads(summary_path.read_text())
            if summary.get("failed_or_timeout_count", 1) != 0:
                raise SystemExit(f"calibration has failures for {chrom}: {summary_path}")
            samples = calibration_samples(args.calibration_runs / chrom)
            predicted = [(d_value, interpolate_runtime(d_value, samples)) for d_value in d_values]
            serial_hours = sum(runtime for _, runtime in predicted) / 3600.0
            node_hours = serial_hours / args.run_parallelism
            n_batches = max(
                args.minimum_batches,
                math.ceil(node_hours / args.target_task_hours),
            )
        else:
            n_batches = max(args.minimum_batches, args.num_batches_per_chrom)
        n_batches = min(n_batches, len(d_values))
        chrom_batch_dir = batch_root / chrom
        chrom_batch_dir.mkdir(exist_ok=True)
        buckets: list[list[int]] = [[] for _ in range(n_batches)]
        bucket_seconds = [0.0] * n_batches
        if args.num_batches_per_chrom is None:
            heap = [(0.0, index) for index in range(n_batches)]
            heapq.heapify(heap)
            # Longest-predicted-work first avoids concentrating pathological D bands.
            for d_value, runtime in sorted(predicted, key=lambda item: (-item[1], item[0])):
                current_seconds, bucket_index = heapq.heappop(heap)
                buckets[bucket_index].append(d_value)
                bucket_seconds[bucket_index] = current_seconds + runtime
                heapq.heappush(heap, (bucket_seconds[bucket_index], bucket_index))
        else:
            for index, d_value in enumerate(d_values):
                buckets[index % n_batches].append(d_value)

        estimated_task_hours = None if node_hours is None else node_hours / n_batches
        for batch_index, bucket in enumerate(buckets):
            batch_path = chrom_batch_dir / f"batch_{batch_index:04d}.txt"
            batch_path.write_text("".join(f"{value}\n" for value in sorted(bucket)))
            rows.append(
                {
                    "task_id": len(rows),
                    "chrom": chrom,
                    "batch_index": batch_index,
                    "batch_file": str(batch_path),
                    "n_d_values": len(bucket),
                    "estimated_task_hours_mean": (
                        f"{bucket_seconds[batch_index] / args.run_parallelism / 3600.0:.4f}"
                        if args.num_batches_per_chrom is None
                        else "NA"
                    ),
                }
            )
        estimates.append(
            {
                "chrom": chrom,
                "chrom_length": length,
                "n_d_values": len(d_values),
                "mean_runtime_sec_per_D": summary.get("mean_runtime_sec_per_D", "NA"),
                "median_runtime_sec_per_D": summary.get("median_runtime_sec_per_D", "NA"),
                "p90_runtime_sec_per_D": summary.get("p90_runtime_sec_per_D", "NA"),
                "calibration_sample_count": len(samples),
                "estimated_serial_process_hours_mean": f"{serial_hours:.3f}" if serial_hours is not None else "NA",
                "estimated_node_hours_mean": f"{node_hours:.3f}" if node_hours is not None else "NA",
                "n_batches": n_batches,
                "estimated_task_hours_mean": f"{estimated_task_hours:.3f}" if estimated_task_hours is not None else "NA",
            }
        )

    manifest = args.out_root / "global_task_manifest.tsv"
    with manifest.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    estimates_path = args.out_root / "per_chrom_production_estimates.tsv"
    with estimates_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(estimates[0]))
        writer.writeheader()
        writer.writerows(estimates)
    print(f"manifest={manifest}")
    print(f"tasks={len(rows)}")
    print(f"estimates={estimates_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
