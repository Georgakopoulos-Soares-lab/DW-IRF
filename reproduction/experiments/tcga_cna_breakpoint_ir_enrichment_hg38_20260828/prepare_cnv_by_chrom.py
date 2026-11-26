#!/usr/bin/env python3
"""Prepare TCGA CNA segment text files into chromosome shards.

This reads the raw Corral TCGA CNA files in place and writes derived per-chrom
TSVs into the experiment output directory. It does not move or modify inputs.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def log(message: str) -> None:
    print(f"[prepare_cnv] {message}", file=sys.stderr, flush=True)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cnv-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--max-files", type=int, default=0)
    args = parser.parse_args()

    out_dir = args.out_dir / "cnv_by_chrom"
    results_dir = args.out_dir / "results"
    metadata_dir = args.out_dir / "metadata"
    out_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    metadata_dir.mkdir(parents=True, exist_ok=True)

    fieldnames = [
        "event_id",
        "source_file",
        "aliquot_id",
        "chrom",
        "start",
        "end",
        "length_bp",
        "num_probes",
        "segment_mean",
        "alteration_type",
    ]
    handles = {}
    writers = {}
    try:
        for chrom in CHROMS:
            handle = (out_dir / f"{chrom}.cnv_segments.tsv").open("w", newline="")
            handles[chrom] = handle
            writers[chrom] = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
            writers[chrom].writeheader()

        files = sorted(args.cnv_dir.glob("*.txt"))
        if args.max_files:
            files = files[: args.max_files]
        if not files:
            raise FileNotFoundError(f"No .txt files found in {args.cnv_dir}")

        required = {"GDC_Aliquot_ID", "Chromosome", "Start", "End", "Num_Probes", "Segment_Mean"}
        summary = {
            "input_dir": str(args.cnv_dir),
            "out_dir": str(args.out_dir),
            "files": 0,
            "rows": 0,
            "bad_rows": 0,
            "chrom_counts": Counter(),
            "alteration_counts": Counter(),
        }
        for file_i, path in enumerate(files, start=1):
            with path.open(newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                missing = required - set(reader.fieldnames or [])
                if missing:
                    raise ValueError(f"Missing columns in {path}: {sorted(missing)}")
                for line_i, row in enumerate(reader, start=2):
                    chrom = row["Chromosome"]
                    if not chrom.startswith("chr"):
                        chrom = "chr" + chrom
                    if chrom not in writers:
                        continue
                    try:
                        start = int(row["Start"])
                        end = int(row["End"])
                        probes = int(float(row["Num_Probes"]))
                        seg_mean = float(row["Segment_Mean"])
                    except Exception:
                        summary["bad_rows"] += 1
                        continue
                    if start < 1 or end < start:
                        summary["bad_rows"] += 1
                        continue
                    alteration = "gain" if seg_mean > 0 else "loss" if seg_mean < 0 else "neutral"
                    writers[chrom].writerow(
                        {
                            "event_id": f"{path.stem}:{line_i}",
                            "source_file": path.name,
                            "aliquot_id": row["GDC_Aliquot_ID"],
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                            "length_bp": end - start + 1,
                            "num_probes": probes,
                            "segment_mean": f"{seg_mean:.6g}",
                            "alteration_type": alteration,
                        }
                    )
                    summary["rows"] += 1
                    summary["chrom_counts"][chrom] += 1
                    summary["alteration_counts"][alteration] += 1
            summary["files"] += 1
            if file_i == 1 or file_i % 250 == 0 or file_i == len(files):
                log(f"prepared {file_i}/{len(files)} files, rows={summary['rows']}")

        json_summary = dict(summary)
        json_summary["chrom_counts"] = dict(summary["chrom_counts"])
        json_summary["alteration_counts"] = dict(summary["alteration_counts"])
        (results_dir / "cnv_prepare_summary.json").write_text(json.dumps(json_summary, indent=2, sort_keys=True) + "\n")
        (metadata_dir / "input_files.tsv").write_text(
            "label\tpath\n"
            f"tcga_cnv_raw_in_place\t{args.cnv_dir}\n"
            f"cnv_by_chrom_derived\t{out_dir}\n"
        )
    finally:
        for handle in handles.values():
            handle.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
