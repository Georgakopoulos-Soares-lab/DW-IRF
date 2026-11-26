#!/usr/bin/env python3
"""Filter compact PAV INV records to callable PASS autosomal analysis events."""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import shutil
import subprocess
from collections import Counter
from pathlib import Path


AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
OUTPUT_FIELDS = (
    "event_id", "sample_index", "sample_id", "chrom", "breakpoint1_0based_cut",
    "breakpoint2_0based_cut", "span_bp", "size_bin", "record_id", "genotype",
    "filter", "call_source", "hap", "hap_variants", "inner_ref", "qry_region",
    "qry_strand", "cov_mean", "cov_prop", "source_vcf_line",
)


def nonreference(gt: str) -> bool:
    return any(token not in {"", ".", "0"} for token in gt.replace("|", "/").split("/"))


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals.sort()
    merged = [intervals[0]]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def read_bed(path: Path) -> dict[str, list[tuple[int, int]]]:
    result = {chrom: [] for chrom in AUTOSOMES}
    with path.open() as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[0] not in result:
                continue
            start, end = int(fields[1]), int(fields[2])
            if start < 0 or end <= start:
                raise ValueError(f"Invalid BED interval at {path}:{line_number}")
            result[fields[0]].append((start, end))
    return {chrom: merge_intervals(values) for chrom, values in result.items()}


def cut_in_intervals(point: int, intervals: list[tuple[int, int]]) -> bool:
    index = bisect.bisect_right(intervals, (point, 1 << 62)) - 1
    return index >= 0 and intervals[index][0] <= point <= intervals[index][1]


def download(url: str, destination: Path) -> None:
    partial = destination.with_suffix(".part")
    subprocess.run(
        ["curl", "-fsSL", "--retry", "5", "--retry-delay", "5", "-o", str(partial), url],
        check=True,
    )
    partial.replace(destination)


def write_tsv(path: Path, rows: list[dict[str, object]], fields: tuple[str, ...] | list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--compact-dir", required=True, type=Path)
    parser.add_argument("--existing-callable-root", required=True, type=Path)
    parser.add_argument("--callable-output-dir", required=True, type=Path)
    parser.add_argument("--chrom-sizes", required=True, type=Path)
    parser.add_argument("--events-output", required=True, type=Path)
    parser.add_argument("--metadata-dir", required=True, type=Path)
    args = parser.parse_args()

    with args.manifest.open(newline="") as handle:
        manifest = sorted(csv.DictReader(handle, delimiter="\t"), key=lambda row: row["sample_id"])
    if len(manifest) != 231 or "HG002" in {row["sample_id"] for row in manifest}:
        raise SystemExit("Expected exactly 231 non-benchmark HPRC2 PAV samples")
    chrom_sizes = {}
    with args.chrom_sizes.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[0] in AUTOSOMES:
                chrom_sizes[fields[0]] = int(fields[1])
    if set(chrom_sizes) != set(AUTOSOMES):
        raise SystemExit("Missing CHM13v2 autosome sizes")

    args.callable_output_dir.mkdir(parents=True, exist_ok=True)
    args.metadata_dir.mkdir(parents=True, exist_ok=True)
    retained_rows: list[dict[str, object]] = []
    sample_rows = []
    size_counts: Counter[str] = Counter()
    seen_event_ids = set()
    total_input_rows = 0
    for sample_index, manifest_row in enumerate(manifest):
        sample = manifest_row["sample_id"]
        compact_path = args.compact_dir / f"{sample}.pav_inversions.tsv.gz"
        if not compact_path.exists():
            raise SystemExit(f"Missing compact inversion file: {compact_path}")
        callable_path = args.callable_output_dir / f"{sample}.CHM13v2.dipcall.bed"
        if not callable_path.exists():
            existing = args.existing_callable_root / sample / f"{sample}.CHM13v2.dipcall.bed"
            if existing.exists():
                shutil.copy2(existing, callable_path)
            else:
                download(manifest_row["confident_bed_https"], callable_path)
        callable_by_chrom = read_bed(callable_path)
        counts: Counter[str] = Counter()
        with gzip.open(compact_path, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                total_input_rows += 1
                counts["extracted_autosomal_inv"] += 1
                if row["filter"] != "PASS":
                    counts["excluded_nonpass"] += 1
                    continue
                if not nonreference(row["genotype"]):
                    counts["excluded_nonreference_gt"] += 1
                    continue
                chrom = row["chrom"]
                b1, b2 = int(row["breakpoint1_0based"]), int(row["breakpoint2_0based"])
                span = int(row["span_bp"])
                if b2 - b1 != span:
                    raise ValueError(f"Breakpoint/span mismatch for {sample} {row['record_id']}")
                if not (0 <= b1 < b2 <= chrom_sizes[chrom]):
                    raise ValueError(f"Out-of-range inversion for {sample} {row['record_id']}")
                if not (
                    cut_in_intervals(b1, callable_by_chrom[chrom])
                    and cut_in_intervals(b2, callable_by_chrom[chrom])
                ):
                    counts["excluded_outside_confident_region"] += 1
                    continue
                event_id = f"{sample}:{row['record_id']}"
                if event_id in seen_event_ids:
                    raise ValueError(f"Duplicate PAV inversion event ID: {event_id}")
                seen_event_ids.add(event_id)
                output = {
                    "event_id": event_id,
                    "sample_index": sample_index,
                    "sample_id": sample,
                    "chrom": chrom,
                    "breakpoint1_0based_cut": b1,
                    "breakpoint2_0based_cut": b2,
                    "span_bp": span,
                    **row,
                }
                retained_rows.append(output)
                counts["retained_primary"] += 1
                size_counts[row["size_bin"]] += 1
        sample_rows.append(
            {
                "sample_index": sample_index,
                "sample_id": sample,
                "compact_inversion_path": str(compact_path),
                "callable_bed_path": str(callable_path),
                **counts,
            }
        )

    retained_rows.sort(key=lambda row: (int(row["sample_index"]), row["chrom"], int(row["breakpoint1_0based_cut"])))
    write_tsv(args.events_output, retained_rows, OUTPUT_FIELDS)
    sample_fields = [
        "sample_index", "sample_id", "compact_inversion_path", "callable_bed_path",
        "extracted_autosomal_inv", "excluded_nonpass", "excluded_nonreference_gt",
        "excluded_outside_confident_region", "retained_primary",
    ]
    write_tsv(args.metadata_dir / "samples_used.tsv", sample_rows, sample_fields)
    ordered_bins = ["50_999bp", "1kb_9999bp", "10kb_99999bp", "100kb_999999bp", "ge_1Mb"]
    write_tsv(
        args.metadata_dir / "size_bin_counts.tsv",
        [{"size_bin": label, "inversion_count": size_counts[label]} for label in ordered_bins],
        ["size_bin", "inversion_count"],
    )
    payload = {
        "individuals": len(manifest),
        "extracted_autosomal_inv_records": total_input_rows,
        "retained_primary_inversions": len(retained_rows),
        "individuals_with_retained_inversions": sum(int(row.get("retained_primary", 0)) > 0 for row in sample_rows),
        "size_bin_counts": dict(size_counts),
        "reference": "T2T-CHM13v2.0/hs1",
        "caller": "PAV 2.4.6.0",
        "filter": "PASS; SVTYPE=INV; non-reference GT; chr1-22; both cut sites in sample dipcall confident BED",
        "breakpoint_rule": "b1=VCF POS and b2=VCF POS+SVLEN as 0-based cut coordinates",
    }
    (args.metadata_dir / "event_preparation_summary.json").write_text(json.dumps(payload, indent=2) + "\n")


if __name__ == "__main__":
    main()
