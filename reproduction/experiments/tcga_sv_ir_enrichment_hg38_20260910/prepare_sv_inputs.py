#!/usr/bin/env python3
"""Prepare staged TCGA BEDPE callsets for tumor-weighted SV-IR analysis.

Each BEDPE file remains a distinct callset. Exact duplicate text records are
removed only within their source file.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
CHROM_SET = set(CHROMS)
POS_RE = re.compile(r"(?:^|;)POS=(\d+)(?:;|$)")


def log(message: str) -> None:
    print(f"[prepare_sv] {message}", file=sys.stderr, flush=True)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def split_multi(value: str) -> list[str]:
    return [part.strip() for part in value.split(",")]


def paired_sample_metadata(row: dict[str, str]) -> dict[str, str]:
    samples = split_multi(row["Sample ID"])
    tissues = split_multi(row["Tissue Type"])
    descriptors = split_multi(row["Tumor Descriptor"])
    specimen_types = split_multi(row["Specimen Type"])
    if not (len(samples) == len(tissues) == len(descriptors) == len(specimen_types)):
        raise ValueError(f"Sample metadata list mismatch for {row['File ID']}")
    entries = [
        {
            "sample": sample,
            "tissue": tissue,
            "descriptor": descriptor,
            "specimen_type": specimen,
        }
        for sample, tissue, descriptor, specimen in zip(samples, tissues, descriptors, specimen_types)
    ]
    tumors = [entry for entry in entries if entry["tissue"] == "Tumor"]
    normals = [entry for entry in entries if entry["tissue"] == "Normal"]
    if len(tumors) != 1 or len(normals) != 1:
        raise ValueError(
            f"Expected one tumor and one normal for {row['File ID']}; "
            f"tumors={tumors}, normals={normals}"
        )
    tumor = tumors[0]
    normal = normals[0]
    return {
        "tumor_sample": tumor["sample"],
        "normal_sample": normal["sample"],
        "tumor_tissue_type": tumor["tissue"],
        "normal_tissue_type": normal["tissue"],
        "tumor_descriptor": tumor["descriptor"],
        "normal_descriptor": normal["descriptor"],
        "tumor_specimen_type": tumor["specimen_type"],
        "normal_specimen_type": normal["specimen_type"],
    }


def tumor_sample_for_row(row: dict[str, str]) -> str:
    return paired_sample_metadata(row)["tumor_sample"]


def unique_case_for_row(row: dict[str, str]) -> str:
    cases = {case for case in split_multi(row["Case ID"]) if case}
    if len(cases) != 1:
        raise ValueError(f"Expected one case for {row['File ID']}, found {sorted(cases)}")
    return next(iter(cases))


def normalize_chrom(value: str) -> str:
    chrom = value.strip()
    if not chrom.startswith("chr"):
        chrom = "chr" + chrom
    if chrom == "chr23":
        return "chrX"
    if chrom == "chr24":
        return "chrY"
    return chrom


def parse_pos(info: str) -> int | None:
    match = POS_RE.search(info)
    return int(match.group(1)) if match else None


def strand_code(strand1: str, strand2: str) -> str:
    table = {("+", "+"): "++", ("+", "-"): "+-", ("-", "+"): "-+", ("-", "-"): "--"}
    return table.get((strand1, strand2), "unknown")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sv-dir", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--sample-sheet", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--expected-files", type=int, default=6636)
    parser.add_argument("--expected-tumors", type=int, default=5387)
    parser.add_argument("--max-files", type=int, default=0)
    args = parser.parse_args()

    derived = args.out_dir / "derived"
    intra_dir = derived / "intrachrom"
    metadata_dir = args.out_dir / "metadata"
    results_dir = args.out_dir / "results"
    for path in (derived, intra_dir, metadata_dir, results_dir):
        path.mkdir(parents=True, exist_ok=True)

    manifest_rows = read_rows(args.manifest)
    sample_rows = read_rows(args.sample_sheet)
    manifest_by_id = {row["id"]: row for row in manifest_rows}
    sample_by_id = {row["File ID"]: row for row in sample_rows}
    if len(manifest_by_id) != len(manifest_rows):
        raise ValueError("Duplicate file IDs in manifest")
    if len(sample_by_id) != len(sample_rows):
        raise ValueError("Duplicate file IDs in sample sheet")
    if set(manifest_by_id) != set(sample_by_id):
        raise ValueError("Manifest and sample sheet contain different file IDs")

    bedpe_paths = sorted(args.sv_dir.glob("*/*.bedpe"))
    if args.max_files:
        bedpe_paths = bedpe_paths[: args.max_files]
    if not bedpe_paths:
        raise FileNotFoundError(f"No BEDPE files found under {args.sv_dir}")
    if not args.max_files and len(bedpe_paths) != args.expected_files:
        raise ValueError(f"Expected {args.expected_files} BEDPE files, found {len(bedpe_paths)}")

    path_records: list[tuple[Path, str, dict[str, str], dict[str, str]]] = []
    present_ids: set[str] = set()
    for path in bedpe_paths:
        file_id = path.parent.name
        if file_id not in manifest_by_id or file_id not in sample_by_id:
            raise ValueError(f"No metadata row for TACC BEDPE directory ID {file_id}")
        manifest = manifest_by_id[file_id]
        sample = sample_by_id[file_id]
        if path.name != manifest["filename"] or path.name != sample["File Name"]:
            raise ValueError(f"Filename mismatch for {file_id}: {path.name}")
        path_records.append((path, file_id, manifest, sample))
        present_ids.add(file_id)

    missing_ids = sorted(set(manifest_by_id) - present_ids)
    present_tumors = sorted({tumor_sample_for_row(sample) for _, _, _, sample in path_records})
    if not args.max_files and len(present_tumors) != args.expected_tumors:
        raise ValueError(f"Expected {args.expected_tumors} recovered tumors, found {len(present_tumors)}")
    tumor_index = {tumor: i for i, tumor in enumerate(present_tumors)}
    tumor_callset_counts = Counter(tumor_sample_for_row(sample) for _, _, _, sample in path_records)

    event_fields = [
        "event_index", "callset_index", "source_line", "chrom1", "pos1", "chrom2", "pos2",
        "strand1", "strand2", "alt1", "alt2", "orientation", "chrom_relation", "source_type", "filter",
    ]
    callset_rows: list[dict[str, object]] = []
    summary: dict[str, object] = {
        "sv_input_dir": str(args.sv_dir),
        "manifest": str(args.manifest),
        "sample_sheet": str(args.sample_sheet),
        "metadata_manifest_rows": len(manifest_rows),
        "bedpe_files_present": len(bedpe_paths),
        "manifest_files_absent": len(missing_ids),
        "recovered_tumor_samples": len(present_tumors),
        "events_written": 0,
        "exact_duplicate_rows_removed": 0,
        "malformed_rows_skipped": 0,
        "noncanonical_chromosome_rows_skipped": 0,
        "missing_pos_rows_skipped": 0,
        "bedpe_pos_convention_mismatches": 0,
        "source_type_counts": Counter(),
        "filter_counts": Counter(),
        "orientation_counts": Counter(),
        "chrom_relation_counts": Counter(),
        "project_callset_counts": Counter(),
    }

    with ExitStack() as stack:
        all_handle = stack.enter_context((derived / "events.tsv").open("w", newline=""))
        all_writer = csv.DictWriter(all_handle, fieldnames=event_fields, delimiter="\t", lineterminator="\n")
        all_writer.writeheader()
        intra_writers: dict[str, csv.DictWriter] = {}
        for chrom in CHROMS:
            handle = stack.enter_context((intra_dir / f"{chrom}.events.tsv").open("w", newline=""))
            writer = csv.DictWriter(handle, fieldnames=event_fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            intra_writers[chrom] = writer

        event_index = 0
        for callset_index, (path, file_id, manifest, sample) in enumerate(path_records):
            sample_meta = paired_sample_metadata(sample)
            tumor = sample_meta["tumor_sample"]
            case_id = unique_case_for_row(sample)
            event_counts = Counter()
            seen_lines: set[str] = set()
            with path.open(newline="") as handle:
                header = handle.readline().rstrip("\n\r")
                if not header.startswith("#"):
                    raise ValueError(f"Missing BEDPE header in {path}")
                fieldnames = header[1:].split("\t")
                required = {
                    "chrom1", "start1", "end1", "chrom2", "start2", "end2", "strand1", "strand2",
                    "alt1", "alt2", "type", "filter", "info1", "info2",
                }
                missing = required - set(fieldnames)
                if missing:
                    raise ValueError(f"Missing BEDPE columns in {path}: {sorted(missing)}")
                reader = csv.DictReader(handle, fieldnames=fieldnames, delimiter="\t")
                for source_line, row in enumerate(reader, start=2):
                    raw_line = "\t".join(row.get(name, "") for name in fieldnames)
                    if raw_line in seen_lines:
                        summary["exact_duplicate_rows_removed"] += 1
                        continue
                    seen_lines.add(raw_line)
                    try:
                        chrom1 = normalize_chrom(row["chrom1"])
                        chrom2 = normalize_chrom(row["chrom2"])
                        start1 = int(row["start1"])
                        start2 = int(row["start2"])
                        pos1 = parse_pos(row["info1"])
                        pos2 = parse_pos(row["info2"])
                    except (KeyError, TypeError, ValueError):
                        summary["malformed_rows_skipped"] += 1
                        continue
                    if chrom1 not in CHROM_SET or chrom2 not in CHROM_SET:
                        summary["noncanonical_chromosome_rows_skipped"] += 1
                        continue
                    if pos1 is None or pos2 is None:
                        summary["missing_pos_rows_skipped"] += 1
                        continue
                    strand1 = row["strand1"]
                    strand2 = row["strand2"]
                    expected1 = start1 if strand1 == "+" else start1 + 1 if strand1 == "-" else None
                    expected2 = start2 if strand2 == "+" else start2 + 1 if strand2 == "-" else None
                    if pos1 != expected1 or pos2 != expected2:
                        summary["bedpe_pos_convention_mismatches"] += 1
                    orientation = strand_code(strand1, strand2)
                    relation = "intra" if chrom1 == chrom2 else "inter"
                    stratum = f"{relation}_{orientation}"
                    event = {
                        "event_index": event_index,
                        "callset_index": callset_index,
                        "source_line": source_line,
                        "chrom1": chrom1,
                        "pos1": pos1,
                        "chrom2": chrom2,
                        "pos2": pos2,
                        "strand1": strand1,
                        "strand2": strand2,
                        "alt1": row["alt1"],
                        "alt2": row["alt2"],
                        "orientation": orientation,
                        "chrom_relation": relation,
                        "source_type": row["type"],
                        "filter": row["filter"],
                    }
                    all_writer.writerow(event)
                    if relation == "intra":
                        intra_writers[chrom1].writerow(event)
                    event_index += 1
                    event_counts["all"] += 1
                    event_counts[stratum] += 1
                    summary["source_type_counts"][row["type"]] += 1
                    summary["filter_counts"][row["filter"]] += 1
                    summary["orientation_counts"][orientation] += 1
                    summary["chrom_relation_counts"][relation] += 1

            callset_rows.append(
                {
                    "callset_index": callset_index,
                    "file_id": file_id,
                    "filename": path.name,
                    "tumor_index": tumor_index[tumor],
                    "tumor_sample": tumor,
                    "normal_sample": sample_meta["normal_sample"],
                    "case_id": case_id,
                    "project_id": sample["Project ID"],
                    "tumor_tissue_type": sample_meta["tumor_tissue_type"],
                    "normal_tissue_type": sample_meta["normal_tissue_type"],
                    "tumor_descriptor": sample_meta["tumor_descriptor"],
                    "normal_descriptor": sample_meta["normal_descriptor"],
                    "tumor_specimen_type": sample_meta["tumor_specimen_type"],
                    "normal_specimen_type": sample_meta["normal_specimen_type"],
                    "manifest_md5": manifest["md5"],
                    "manifest_size_bytes": manifest["size"],
                    "callsets_for_tumor": tumor_callset_counts[tumor],
                    "events_all": event_counts["all"],
                    **{
                        f"events_{relation}_{orient}": event_counts[f"{relation}_{orient}"]
                        for relation in ("intra", "inter")
                        for orient in ("++", "+-", "-+", "--", "unknown")
                    },
                }
            )
            summary["project_callset_counts"][sample["Project ID"]] += 1
            summary["events_written"] = event_index
            if callset_index == 0 or (callset_index + 1) % 250 == 0 or callset_index + 1 == len(path_records):
                log(f"prepared {callset_index + 1}/{len(path_records)} callsets; events={event_index}")

    callset_fields = list(callset_rows[0])
    with (derived / "callsets.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=callset_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(callset_rows)

    sample_mapping_fields = [
        "callset_index", "file_id", "filename", "case_id", "project_id", "tumor_sample", "normal_sample",
        "tumor_tissue_type", "normal_tissue_type", "tumor_descriptor", "normal_descriptor",
        "tumor_specimen_type", "normal_specimen_type", "callsets_for_tumor", "manifest_md5",
        "manifest_size_bytes", "events_all",
    ]
    with (metadata_dir / "sample_mapping.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=sample_mapping_fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(callset_rows)

    with (metadata_dir / "missing_manifest_files.tsv").open("w", newline="") as handle:
        fields = ["file_id", "filename", "tumor_sample", "case_id", "project_id", "tumor_still_represented"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for file_id in missing_ids:
            sample = sample_by_id[file_id]
            tumor = tumor_sample_for_row(sample)
            writer.writerow(
                {
                    "file_id": file_id,
                    "filename": manifest_by_id[file_id]["filename"],
                    "tumor_sample": tumor,
                    "case_id": unique_case_for_row(sample),
                    "project_id": sample["Project ID"],
                    "tumor_still_represented": int(tumor in tumor_index),
                }
            )

    summary["source_type_counts"] = dict(summary["source_type_counts"])
    summary["filter_counts"] = dict(summary["filter_counts"])
    summary["orientation_counts"] = dict(summary["orientation_counts"])
    summary["chrom_relation_counts"] = dict(summary["chrom_relation_counts"])
    summary["project_callset_counts"] = dict(summary["project_callset_counts"])
    summary["callsets_per_tumor_distribution"] = dict(Counter(tumor_callset_counts.values()))
    summary["sv_type_inference_performed"] = False
    (metadata_dir / "prepare_summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    (metadata_dir / "input_files.tsv").write_text(
        "input_type\tpath\taccess\n"
        f"tcga_sv_bedpe\t{args.sv_dir}\tstaged_unchanged_from_corral\n"
        f"gdc_manifest\t{args.manifest}\tstaged_metadata\n"
        f"gdc_sample_sheet\t{args.sample_sheet}\tstaged_metadata\n"
    )
    log(f"complete: callsets={len(callset_rows)} tumors={len(present_tumors)} events={event_index}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
