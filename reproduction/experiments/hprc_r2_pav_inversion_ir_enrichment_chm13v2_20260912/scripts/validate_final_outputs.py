#!/usr/bin/env python3
"""Cross-check compact PAV inversion analysis outputs after the full run."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path


EXPECTED_SAMPLES = 231
EXPECTED_EVENTS = 4_738
EXPECTED_SAME_IR_EVENTS = 2_571
EXPECTED_NULL_ITERATIONS = 1_000
EXPECTED_NULL_SAME_IR_MATCHES = 3_973
EXPECTED_SIZE_COUNTS = {
    "50_999bp": 100,
    "1kb_9999bp": 622,
    "10kb_99999bp": 1_618,
    "100kb_999999bp": 2_273,
    "ge_1Mb": 125,
}


def read_tsv(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--experiment-dir", required=True, type=Path)
    args = parser.parse_args()
    root = args.experiment_dir.resolve()
    checks: list[tuple[str, str, str]] = []

    def record(name: str, ok: bool, details: str) -> None:
        checks.append((name, "PASS" if ok else "FAIL", details))

    manifest = list(read_tsv(root / "metadata/extraction_manifest.tsv"))
    manifest_samples = [row["sample_id"] for row in manifest]
    statuses = Counter(row["status"] for row in manifest)
    record(
        "incremental_extraction_manifest",
        len(manifest) == EXPECTED_SAMPLES
        and len(set(manifest_samples)) == EXPECTED_SAMPLES
        and all(row["source_deleted_after_verification"] == "True" for row in manifest),
        f"rows={len(manifest)} unique_samples={len(set(manifest_samples))} "
        f"statuses={dict(statuses)} all_sources_deleted="
        f"{all(row['source_deleted_after_verification'] == 'True' for row in manifest)}",
    )

    events = list(read_tsv(root / "compact/cohort_inversions.primary.tsv"))
    event_ids = [row["event_id"] for row in events]
    samples = {row["sample_id"] for row in events}
    size_counts = Counter(row["size_bin"] for row in events)
    record(
        "primary_event_identity",
        len(events) == EXPECTED_EVENTS and len(set(event_ids)) == len(events),
        f"rows={len(events)} unique_event_ids={len(set(event_ids))}",
    )
    record(
        "primary_sample_count",
        len(samples) == EXPECTED_SAMPLES,
        f"unique_samples={len(samples)} expected={EXPECTED_SAMPLES}",
    )
    record(
        "primary_filters",
        all(
            row["filter"] == "PASS"
            and row["genotype"] not in {"0/0", "0|0", "./.", ".|."}
            and int(row["span_bp"]) >= 50
            and row["chrom"] in {f"chr{i}" for i in range(1, 23)}
            for row in events
        ),
        "all records are PASS, non-reference, >=50 bp, and chr1-22",
    )
    span_failures = sum(
        int(row["breakpoint2_0based_cut"])
        - int(row["breakpoint1_0based_cut"])
        != int(row["span_bp"])
        for row in events
    )
    record("event_spans", span_failures == 0, f"span_mismatches={span_failures}")
    record(
        "size_bin_counts",
        dict(size_counts) == EXPECTED_SIZE_COUNTS,
        f"observed={dict(size_counts)} expected={EXPECTED_SIZE_COUNTS}",
    )

    event_lookup = {row["event_id"]: row for row in events}
    mappings = list(read_tsv(root / "results/inversion_ir_mapping.tsv"))
    mapped_events = {row["event_id"] for row in mappings}
    missing_event_refs = sum(row["event_id"] not in event_lookup for row in mappings)
    d_failures = 0
    orientation_failures = 0
    min_markers = defaultdict(int)
    for row in mappings:
        left_start = int(row["left_start_0based"])
        left_end = int(row["left_end_0based"])
        right_start = int(row["right_start_0based"])
        right_end = int(row["right_end_0based"])
        left_breakpoint = int(row["left_breakpoint"])
        right_breakpoint = int(row["right_breakpoint"])
        u_left = (left_breakpoint - left_start) / (left_end - left_start)
        u_right = (right_end - right_breakpoint) / (right_end - right_start)
        d = abs(u_left - u_right)
        if not (
            math.isclose(u_left, float(row["u_left"]), abs_tol=1e-12)
            and math.isclose(u_right, float(row["u_right_reversed"]), abs_tol=1e-12)
            and math.isclose(d, float(row["d_homology"]), abs_tol=1e-12)
        ):
            d_failures += 1
        if not (
            left_start <= left_breakpoint <= left_end
            and right_start <= right_breakpoint <= right_end
            and left_end <= right_start
        ):
            orientation_failures += 1
        min_markers[row["event_id"]] += int(row["is_min_d_for_event"])
    record(
        "same_ir_mapping_identity",
        missing_event_refs == 0 and len(mapped_events) == EXPECTED_SAME_IR_EVENTS,
        f"mapping_rows={len(mappings)} unique_events={len(mapped_events)} "
        f"missing_event_references={missing_event_refs}",
    )
    record(
        "same_ir_arm_geometry",
        orientation_failures == 0,
        f"invalid_opposite_arm_mappings={orientation_failures}",
    )
    record(
        "homologous_offset_recalculation",
        d_failures == 0,
        f"recalculation_mismatches={d_failures}",
    )
    bad_min_markers = sum(value != 1 for value in min_markers.values())
    record(
        "one_event_level_minimum_d",
        bad_min_markers == 0,
        f"events_with_nonunique_minimum_marker={bad_min_markers}",
    )

    null_iterations = set()
    null_rows = 0
    for row in read_tsv(root / "null/circular_shift_null_iterations.tsv.gz"):
        null_rows += 1
        null_iterations.add(int(row["iteration"]))
    record(
        "null_iteration_coverage",
        null_iterations == set(range(1, EXPECTED_NULL_ITERATIONS + 1)),
        f"rows={null_rows} unique_iterations={len(null_iterations)} "
        f"range={min(null_iterations)}-{max(null_iterations)}",
    )

    null_matches = list(read_tsv(root / "null/same_ir_null_event_matches.tsv.gz"))
    null_match_keys = {(row["iteration"], row["event_id"]) for row in null_matches}
    record(
        "null_homology_event_trace",
        len(null_matches) == EXPECTED_NULL_SAME_IR_MATCHES
        and len(null_match_keys) == len(null_matches),
        f"rows={len(null_matches)} unique_iteration_event_pairs={len(null_match_keys)}",
    )
    audit_rows = list(read_tsv(root / "results/homology_null_interval_audit.tsv"))
    audit_failures = sum(
        row["recalculation_status"] != "PASS"
        or not math.isclose(float(row["maximum_recalculation_difference"]), 0.0, abs_tol=1e-12)
        for row in audit_rows
    )
    record(
        "homology_aggregate_recalculation",
        len(audit_rows) == 28 and audit_failures == 0,
        f"rows={len(audit_rows)} failed_recalculations={audit_failures}",
    )

    per_sample = list(read_tsv(root / "results/per_sample_inversion_statistics.tsv"))
    per_sample_ids = {row["sample_id"] for row in per_sample}
    record(
        "per_sample_output_coverage",
        per_sample_ids == samples,
        f"output_samples={len(per_sample_ids)} primary_samples={len(samples)}",
    )

    output = root / "metadata/postrun_validation.tsv"
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["check", "status", "details"])
        writer.writerows(checks)

    failed = [name for name, status, _ in checks if status != "PASS"]
    print(f"Wrote {output}")
    print(f"Checks: {len(checks)}; passed: {len(checks) - len(failed)}; failed: {len(failed)}")
    if failed:
        raise SystemExit("Failed checks: " + ", ".join(failed))


if __name__ == "__main__":
    main()
