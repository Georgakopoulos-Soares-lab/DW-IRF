#!/usr/bin/env python3
"""Extract callable PASS SNV positions from single-sample HPRC2 merged VCFs."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
from array import array
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
CLASS_NAMES = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
CLASS_TO_CODE = {name: code for code, name in enumerate(CLASS_NAMES)}
AMBIGUOUS_CLASS = 255
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def load_primary_inputs(manifest: Path, raw_dir: Path) -> dict[str, dict[str, Path]]:
    samples: dict[str, dict[str, Path]] = {}
    with manifest.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["primary_cohort"] != "yes":
                continue
            samples.setdefault(row["sample_id"], {})[row["data_type"]] = raw_dir / row["relative_path"]
    required = {"merged_vcf", "dipcall_confident_bed"}
    incomplete = {sample: sorted(required - set(files)) for sample, files in samples.items() if required - set(files)}
    if incomplete:
        raise SystemExit(f"Incomplete sample inputs: {incomplete}")
    missing = [str(path) for files in samples.values() for path in files.values() if not path.exists()]
    if missing:
        raise SystemExit(f"Missing downloaded inputs (first 10): {missing[:10]}")
    return samples


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals.sort()
    merged = [intervals[0]]
    for start, end in intervals[1:]:
        old_start, old_end = merged[-1]
        if start <= old_end:
            merged[-1] = (old_start, max(old_end, end))
        else:
            merged.append((start, end))
    return merged


def read_callable_bed(path: Path) -> dict[str, list[tuple[int, int]]]:
    by_chrom = {chrom: [] for chrom in AUTOSOMES}
    with path.open() as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[0] not in by_chrom:
                continue
            start, end = int(fields[1]), int(fields[2])
            if start < 0 or end <= start:
                raise ValueError(f"Invalid BED interval at {path}:{line_number}")
            by_chrom[fields[0]].append((start, end))
    return {chrom: merge_intervals(intervals) for chrom, intervals in by_chrom.items()}


def canonical_class(ref: str, alt: str) -> int:
    ref, alt = ref.upper(), alt.upper()
    if ref in {"A", "G"}:
        ref, alt = COMPLEMENT[ref], COMPLEMENT[alt]
    return CLASS_TO_CODE[f"{ref}>{alt}"]


def parse_gt(format_field: str, sample_field: str) -> set[int]:
    keys = format_field.split(":")
    try:
        gt_index = keys.index("GT")
    except ValueError:
        return set()
    values = sample_field.split(":")
    if gt_index >= len(values):
        return set()
    result: set[int] = set()
    for token in values[gt_index].replace("|", "/").split("/"):
        if token in {"", ".", "0"}:
            continue
        try:
            result.add(int(token))
        except ValueError:
            return set()
    return result


def process_sample(
    sample: str,
    vcf_path_text: str,
    bed_path_text: str,
    output_dir_text: str,
    expected_sizes: dict[str, int],
) -> dict[str, object]:
    vcf_path = Path(vcf_path_text)
    bed_path = Path(bed_path_text)
    output_dir = Path(output_dir_text)
    output_dir.mkdir(parents=True, exist_ok=True)
    callable_by_chrom = read_callable_bed(bed_path)

    positions_path = output_dir / f"{sample}.positions.u32"
    classes_path = output_dir / f"{sample}.classes.u8"
    positions_tmp = positions_path.with_suffix(positions_path.suffix + ".tmp")
    classes_tmp = classes_path.with_suffix(classes_path.suffix + ".tmp")

    positions_by_chrom = {chrom: array("I") for chrom in AUTOSOMES}
    classes_by_chrom = {chrom: bytearray() for chrom in AUTOSOMES}
    callable_index = {chrom: 0 for chrom in AUTOSOMES}
    pending_key: tuple[str, int] | None = None
    pending_classes: set[int] = set()

    counters = {
        "vcf_records": 0,
        "pass_records": 0,
        "candidate_snv_records": 0,
        "candidate_snv_positions": 0,
        "snv_positions_outside_callable": 0,
        "snv_positions_retained": 0,
        "duplicate_snv_records_collapsed": 0,
        "ambiguous_multiallelic_positions": 0,
    }
    observed_contigs: dict[str, int] = {}

    def flush_pending() -> None:
        nonlocal pending_key, pending_classes
        if pending_key is None:
            return
        chrom, pos0 = pending_key
        counters["candidate_snv_positions"] += 1
        intervals = callable_by_chrom[chrom]
        idx = callable_index[chrom]
        while idx < len(intervals) and intervals[idx][1] <= pos0:
            idx += 1
        callable_index[chrom] = idx
        if idx >= len(intervals) or not (intervals[idx][0] <= pos0 < intervals[idx][1]):
            counters["snv_positions_outside_callable"] += 1
        else:
            positions_by_chrom[chrom].append(pos0)
            if len(pending_classes) == 1:
                classes_by_chrom[chrom].append(next(iter(pending_classes)))
            else:
                classes_by_chrom[chrom].append(AMBIGUOUS_CLASS)
                counters["ambiguous_multiallelic_positions"] += 1
            counters["snv_positions_retained"] += 1
        pending_key = None
        pending_classes = set()

    with gzip.open(vcf_path, "rt") as handle:
        for line in handle:
            if line.startswith("##contig=<ID="):
                content = line.strip()[len("##contig=<") : -1]
                attributes = dict(item.split("=", 1) for item in content.split(",") if "=" in item)
                if attributes.get("ID") in expected_sizes and "length" in attributes:
                    observed_contigs[attributes["ID"]] = int(attributes["length"])
                continue
            if line.startswith("#"):
                continue
            counters["vcf_records"] += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                raise ValueError(f"Malformed single-sample VCF record in {vcf_path}")
            chrom, pos_text, _id, ref, alt_text, _qual, filt, _info, fmt, sample_value = fields[:10]
            if chrom not in positions_by_chrom or filt != "PASS":
                continue
            counters["pass_records"] += 1
            ref = ref.upper()
            if len(ref) != 1 or ref not in COMPLEMENT:
                continue
            alt_alleles = alt_text.split(",")
            called_indices = parse_gt(fmt, sample_value)
            if not called_indices or max(called_indices) > len(alt_alleles):
                continue
            called_alts = [alt_alleles[index - 1].upper() for index in called_indices]
            if any(len(alt) != 1 or alt not in COMPLEMENT for alt in called_alts):
                continue
            counters["candidate_snv_records"] += 1
            pos0 = int(pos_text) - 1
            key = (chrom, pos0)
            classes = {canonical_class(ref, alt) for alt in called_alts if alt != ref}
            if not classes:
                continue
            if pending_key is not None and key != pending_key:
                flush_pending()
            if pending_key == key:
                counters["duplicate_snv_records_collapsed"] += 1
            else:
                pending_key = key
            pending_classes.update(classes)
    flush_pending()
    if observed_contigs != expected_sizes:
        raise ValueError(
            f"VCF contig mismatch for {sample}: observed={observed_contigs}, expected={expected_sizes}"
        )

    offsets: list[dict[str, int | str]] = []
    running = 0
    with positions_tmp.open("wb") as position_handle, classes_tmp.open("wb") as class_handle:
        for chrom in AUTOSOMES:
            positions = positions_by_chrom[chrom]
            classes = classes_by_chrom[chrom]
            if len(positions) != len(classes):
                raise AssertionError(f"Position/class count mismatch for {sample} {chrom}")
            positions.tofile(position_handle)
            class_handle.write(classes)
            offsets.append({"chrom": chrom, "start_index": running, "count": len(positions)})
            running += len(positions)
    os.replace(positions_tmp, positions_path)
    os.replace(classes_tmp, classes_path)

    callable_summary = []
    for chrom in AUTOSOMES:
        intervals = callable_by_chrom[chrom]
        callable_summary.append(
            {
                "sample_id": sample,
                "chrom": chrom,
                "callable_intervals": len(intervals),
                "callable_bp": sum(end - start for start, end in intervals),
            }
        )
    return {
        "sample_id": sample,
        "contig_sizes_match": "yes",
        "positions_path": str(positions_path),
        "classes_path": str(classes_path),
        "offsets": offsets,
        "callable_summary": callable_summary,
        **counters,
    }


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--raw-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--metadata-dir", required=True, type=Path)
    parser.add_argument("--chrom-sizes", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=24)
    parser.add_argument("--sample", action="append", default=[], help="Restrict to a named sample (repeatable).")
    args = parser.parse_args()

    inputs = load_primary_inputs(args.manifest, args.raw_dir)
    if args.sample:
        requested = set(args.sample)
        missing_requested = sorted(requested - set(inputs))
        if missing_requested:
            raise SystemExit(f"Requested samples are absent from the primary manifest: {missing_requested}")
        inputs = {sample: files for sample, files in inputs.items() if sample in requested}
    expected_sizes: dict[str, int] = {}
    with args.chrom_sizes.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[0] in AUTOSOMES:
                expected_sizes[fields[0]] = int(fields[1])
    if set(expected_sizes) != set(AUTOSOMES):
        raise SystemExit("Chromosome-size input does not contain chr1-chr22")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    print(f"Preprocessing {len(inputs)} samples with {args.workers} workers", flush=True)

    results: list[dict[str, object]] = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(
                process_sample,
                sample,
                str(files["merged_vcf"]),
                str(files["dipcall_confident_bed"]),
                str(args.output_dir),
                expected_sizes,
            ): sample
            for sample, files in inputs.items()
        }
        for completed, future in enumerate(as_completed(futures), 1):
            results.append(future.result())
            if completed % 10 == 0:
                print(f"completed={completed}/{len(futures)}", flush=True)

    results.sort(key=lambda row: str(row["sample_id"]))
    summary_fields = [
        "sample_id",
        "positions_path",
        "classes_path",
        "contig_sizes_match",
        "vcf_records",
        "pass_records",
        "candidate_snv_records",
        "candidate_snv_positions",
        "snv_positions_outside_callable",
        "snv_positions_retained",
        "duplicate_snv_records_collapsed",
        "ambiguous_multiallelic_positions",
    ]
    write_tsv(args.metadata_dir / "preprocessing_summary.tsv", results, summary_fields)

    index_rows = []
    callable_rows = []
    for result in results:
        callable_rows.extend(result["callable_summary"])
        for offset in result["offsets"]:
            index_rows.append(
                {
                    "sample_id": result["sample_id"],
                    "chrom": offset["chrom"],
                    "start_index": offset["start_index"],
                    "count": offset["count"],
                    "positions_path": result["positions_path"],
                    "classes_path": result["classes_path"],
                }
            )
    write_tsv(
        args.metadata_dir / "preprocessed_sample_index.tsv",
        index_rows,
        ["sample_id", "chrom", "start_index", "count", "positions_path", "classes_path"],
    )
    write_tsv(
        args.metadata_dir / "callable_region_summary.tsv",
        callable_rows,
        ["sample_id", "chrom", "callable_intervals", "callable_bp"],
    )

    totals = {field: sum(int(row[field]) for row in results) for field in summary_fields[4:]}
    totals["samples"] = len(results)
    with (args.metadata_dir / "preprocessing_totals.json").open("w") as handle:
        json.dump(totals, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print(json.dumps(totals, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
