#!/usr/bin/env python3
"""Audit TCGA combined-variant mutation strings by event length and allele type.

The original enrichment pipeline counted every parsed mutation interval that had
any overlap with the lifted IR-arm mask. This script streams the same source TSVs
and reports the event-length and REF/ALT breakdown needed to decide whether the
paper should describe the result as SNV-specific or as a broader somatic
mutation-event analysis.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from bisect import bisect_left, bisect_right
from collections import Counter
from pathlib import Path
from typing import Iterable


BASES = set("ACGT")


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def parse_mutation(mut: str):
    try:
        chrom_raw, span, ref, alt = mut.split(":", 3)
        start_s, end_s = span.split("-", 1)
        chrom = chrom_raw if chrom_raw.startswith("chr") else "chr" + chrom_raw
        start_1based = int(start_s)
        end_1based = int(end_s)
    except Exception:
        return None

    start0 = start_1based - 1
    end0 = end_1based
    if end0 <= start0:
        end0 = start0 + 1

    return {
        "chrom": chrom,
        "start": start0,
        "end": end0,
        "span_bp": end0 - start0,
        "ref": ref,
        "alt": alt,
    }


def allele_len(allele: str) -> int:
    allele = allele.strip()
    if allele in {"", ".", "-"}:
        return 0
    return len(allele)


def is_strict_base(allele: str) -> bool:
    return len(allele) == 1 and allele.upper() in BASES


def classify_event(ref: str, alt: str, span_bp: int) -> str:
    alts = [a for a in alt.split(",") if a != ""]
    if not alts:
        return "missing_alt"

    ref_len = allele_len(ref)
    alt_lens = [allele_len(a) for a in alts]
    strict_ref = is_strict_base(ref)
    strict_alts = all(is_strict_base(a) for a in alts)

    if span_bp == 1 and strict_ref and strict_alts:
        return "snv"
    if len(alts) > 1:
        return "multiallelic_non_snv"
    if ref_len == span_bp and alt_lens[0] == span_bp and span_bp > 1:
        return "mnv_or_block_substitution"
    if alt_lens[0] > ref_len:
        return "insertion_like"
    if alt_lens[0] < ref_len or span_bp > 1:
        return "deletion_or_spanning"
    return "other_non_snv"


def load_intervals(path: Path):
    intervals: dict[str, tuple[list[int], list[tuple[int, int]]]] = {}
    raw_intervals: dict[str, list[tuple[int, int]]] = {}
    with open_text(path) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            if len(row) < 3:
                continue
            chrom, start_s, end_s = row[:3]
            start = int(start_s)
            end = int(end_s)
            if end <= start:
                continue
            raw_intervals.setdefault(chrom, []).append((start, end))
    for chrom, chrom_intervals in raw_intervals.items():
        chrom_intervals.sort()
        intervals[chrom] = ([s for s, _ in chrom_intervals], chrom_intervals)
    return intervals


def interval_overlap_bp(intervals, chrom: str, start: int, end: int) -> int:
    indexed = intervals.get(chrom)
    if not indexed:
        return 0
    starts, chrom_intervals = indexed
    i = max(0, bisect_right(starts, start) - 1)
    total = 0
    while i < len(chrom_intervals):
        s, e = chrom_intervals[i]
        if s >= end:
            break
        if e > start:
            total += max(0, min(e, end) - max(s, start))
        i += 1
    return total


def iter_input_files(path: Path) -> Iterable[Path]:
    if path.is_file():
        yield path
        return
    patterns = ["*.tsv", "*.tsv.gz"]
    for pattern in patterns:
        yield from sorted(path.glob(pattern))


def add_top_longest(top: list[dict], record: dict, file_path: Path, line_no: int, event_type: str, limit: int):
    alt_lengths = [allele_len(a) for a in record["alt"].split(",") if a != ""]
    item = {
        "span_bp": record["span_bp"],
        "chrom": record["chrom"],
        "start": record["start"],
        "end": record["end"],
        "ref_len": allele_len(record["ref"]),
        "alt_len_max": max(alt_lengths) if alt_lengths else 0,
        "event_type": event_type,
        "source_file": str(file_path),
        "line_number": line_no,
        "mutation": f'{record["chrom"]}:{record["start"] + 1}-{record["end"]}:{record["ref"]}:{record["alt"]}',
    }
    top.append(item)
    top.sort(key=lambda x: (x["span_bp"], x["ref_len"], x["alt_len_max"]), reverse=True)
    del top[limit:]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tcga-dir", required=True, type=Path, help="Directory or single TSV/TSV.GZ file.")
    parser.add_argument("--ir-bed", type=Path, help="Optional lifted IR-arm BED for any/full/partial overlap audit.")
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-type-tsv", type=Path)
    parser.add_argument("--out-length-tsv", type=Path)
    parser.add_argument("--max-files", type=int)
    parser.add_argument("--shard-count", type=int, default=1)
    parser.add_argument("--shard-index", type=int, default=0)
    parser.add_argument("--top-longest", type=int, default=25)
    args = parser.parse_args()

    if args.shard_count < 1:
        raise ValueError("--shard-count must be at least 1")
    if args.shard_index < 0 or args.shard_index >= args.shard_count:
        raise ValueError("--shard-index must satisfy 0 <= index < shard-count")

    ir_intervals = load_intervals(args.ir_bed) if args.ir_bed else None
    files = list(iter_input_files(args.tcga_dir))
    if args.max_files:
        files = files[: args.max_files]
    files = [p for i, p in enumerate(files) if i % args.shard_count == args.shard_index]
    if not files:
        raise FileNotFoundError(f"No TSV inputs found in {args.tcga_dir}")

    totals = Counter()
    type_counts = Counter()
    type_ir_counts = Counter()
    span_counts = Counter()
    ref_len_counts = Counter()
    alt_len_counts = Counter()
    overlap_counts = Counter()
    cancer_type_counts = Counter()
    top_longest: list[dict] = []

    for file_path in files:
        with open_text(file_path) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            try:
                mutation_i = header.index("mutation")
            except ValueError as exc:
                raise ValueError(f"Missing mutation column in {file_path}") from exc
            cancer_i = header.index("cancer") if "cancer" in header else None

            for line_no, line in enumerate(fh, start=2):
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= mutation_i:
                    totals["bad_rows"] += 1
                    continue
                record = parse_mutation(parts[mutation_i])
                if record is None:
                    totals["bad_rows"] += 1
                    continue

                event_type = classify_event(record["ref"], record["alt"], record["span_bp"])
                totals["events"] += 1
                type_counts[event_type] += 1
                span_counts[str(record["span_bp"])] += 1
                ref_len_counts[str(allele_len(record["ref"]))] += 1
                alt_lengths = [allele_len(a) for a in record["alt"].split(",") if a != ""]
                alt_len_counts[str(max(alt_lengths) if alt_lengths else 0)] += 1
                if cancer_i is not None and len(parts) > cancer_i:
                    cancer_type_counts[(parts[cancer_i], event_type)] += 1

                if ir_intervals is not None:
                    overlap_bp = interval_overlap_bp(
                        ir_intervals,
                        record["chrom"],
                        record["start"],
                        record["end"],
                    )
                    if overlap_bp <= 0:
                        overlap_counts["outside_ir"] += 1
                    elif overlap_bp >= record["span_bp"]:
                        overlap_counts["fully_inside_ir"] += 1
                        type_ir_counts[event_type] += 1
                    else:
                        overlap_counts["partially_overlaps_ir"] += 1
                        type_ir_counts[event_type] += 1

                add_top_longest(top_longest, record, file_path, line_no, event_type, args.top_longest)

    max_span = max((int(k) for k in span_counts), default=0)
    summary = {
        "files": len(files),
        "shard_count": args.shard_count,
        "shard_index": args.shard_index,
        "total_events": totals["events"],
        "bad_rows": totals["bad_rows"],
        "max_span_bp": max_span,
        "event_type_counts": dict(type_counts),
        "event_type_fractions": {k: v / totals["events"] for k, v in type_counts.items()},
        "ir_overlap_counts": dict(overlap_counts),
        "event_type_counts_any_ir_overlap": dict(type_ir_counts),
        "span_bp_counts": dict(span_counts),
        "ref_len_counts": dict(ref_len_counts),
        "alt_len_max_counts": dict(alt_len_counts),
        "top_longest": top_longest,
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(summary, indent=2) + "\n")

    if args.out_type_tsv:
        args.out_type_tsv.parent.mkdir(parents=True, exist_ok=True)
        with args.out_type_tsv.open("w", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["event_type", "events", "fraction", "events_with_any_ir_overlap"])
            for event_type, count in type_counts.most_common():
                writer.writerow([event_type, count, count / totals["events"], type_ir_counts.get(event_type, 0)])

    if args.out_length_tsv:
        args.out_length_tsv.parent.mkdir(parents=True, exist_ok=True)
        with args.out_length_tsv.open("w", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["span_bp", "events"])
            for span_s, count in sorted(span_counts.items(), key=lambda item: int(item[0])):
                writer.writerow([span_s, count])


if __name__ == "__main__":
    main()
