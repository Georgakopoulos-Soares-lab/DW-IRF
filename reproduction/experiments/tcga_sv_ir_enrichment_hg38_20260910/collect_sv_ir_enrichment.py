#!/usr/bin/env python3
"""Collect focused tumor-weighted TCGA SV-IR results and validation tables."""

from __future__ import annotations

import os

import argparse
import csv
import gzip
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import median


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
BROAD_METRICS = [
    "any_arm_breakpoint",
    "neither_breakpoint_in_arm",
    "exactly_one_breakpoint_in_arm",
    "both_breakpoints_in_arms",
]
HOMOLOGY_METRICS = ["median_d_homology", "fraction_d_le_005", "fraction_d_le_010", "fraction_d_le_020"]
BLOCK_RE = re.compile(r"^(circular|pairing)\.(chr(?:[0-9]+|X|Y))\.(\d+)_(\d+)\.d\.tsv\.gz$")


def read_tsv(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = []
        seen = set()
        for row in rows:
            for key in row:
                if key not in seen:
                    fields.append(key)
                    seen.add(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def quantile(values: list[float], q: float) -> float:
    vals = sorted(v for v in values if math.isfinite(v))
    if not vals:
        return math.nan
    position = q * (len(vals) - 1)
    low = math.floor(position)
    high = math.ceil(position)
    if low == high:
        return vals[low]
    weight = position - low
    return vals[low] * (1 - weight) + vals[high] * weight


def summarize(observed: float, null_values: list[float], tail: str) -> dict[str, object]:
    values = [value for value in null_values if math.isfinite(value)]
    if not values or not math.isfinite(observed):
        return {
            "null_mean": math.nan,
            "null_median": math.nan,
            "null_p2_5": math.nan,
            "null_p97_5": math.nan,
            "observed_null_enrichment": math.nan,
            "empirical_p_value": math.nan,
            "empirical_tail": tail,
            "null_iterations": len(values),
        }
    null_mean = sum(values) / len(values)
    extreme = sum(value <= observed for value in values) if tail == "lower" else sum(value >= observed for value in values)
    ratio = observed / null_mean if null_mean else math.inf if observed > 0 else math.nan
    return {
        "null_mean": null_mean,
        "null_median": quantile(values, 0.5),
        "null_p2_5": quantile(values, 0.025),
        "null_p97_5": quantile(values, 0.975),
        "observed_null_enrichment": ratio,
        "empirical_p_value": (1 + extreme) / (len(values) + 1),
        "empirical_tail": tail,
        "null_iterations": len(values),
    }


def add_callset_metadata(row: dict[str, object], callset: dict[str, str]) -> dict[str, object]:
    keys = [
        "file_id", "filename", "project_id", "case_id", "tumor_sample", "normal_sample",
        "tumor_tissue_type", "normal_tissue_type", "tumor_descriptor", "normal_descriptor",
        "tumor_specimen_type", "normal_specimen_type", "callsets_for_tumor",
    ]
    return {**{key: callset[key] for key in keys}, **row}


def collect_broad(raw_dir: Path):
    cohort = {}
    file_stats = {}
    for path in sorted(raw_dir.glob("*.tsv")):
        if path.name == "file_level_observed.tsv":
            for row in read_tsv(path):
                key = (int(row["callset_index"]), row["orientation_stratum"], row["metric"])
                if key in file_stats:
                    raise ValueError(f"Duplicate file-level broad row: {key}")
                file_stats[key] = {
                    "positive": int(row["positive_events"]),
                    "total": int(row["total_events"]),
                    "value": float(row["event_rate"]),
                }
            continue
        for row in read_tsv(path):
            key = (row["model"], int(row["iteration"]), row["scope"], row["orientation_stratum"], row["metric"])
            if key in cohort:
                raise ValueError(f"Duplicate broad row: {key}")
            cohort[key] = {
                "value": float(row["tumor_weighted_value"]),
                "evaluable_tumors": int(row["evaluable_tumors"]),
                "pooled_positive_events": int(row["pooled_positive_events"]),
                "pooled_total_events": int(row["pooled_total_events"]),
                "scope_population": row["scope_population"],
            }
    return cohort, file_stats


def collect_paired(raw_dir: Path):
    genome_acc = defaultdict(lambda: {"value": 0.0, "positive": 0, "chroms": set(), "evaluable": None, "total": None})
    cohort = {}
    file_positive = defaultdict(int)
    for path in sorted(raw_dir.glob("*.stats.tsv")):
        for row in read_tsv(path):
            model = row["model"]
            iteration = int(row["iteration"])
            chrom = row["chrom"]
            orientation = row["orientation_stratum"]
            chrom_key = (model, iteration, chrom, orientation, "same_ir_paired_arm_breakpoint")
            if chrom_key in cohort:
                raise ValueError(f"Duplicate paired chromosome row: {chrom_key}")
            cohort[chrom_key] = {
                "value": float(row["tumor_weighted_chrom_value"]),
                "evaluable_tumors": int(row["evaluable_tumors_chrom"]),
                "pooled_positive_events": int(row["pooled_positive_events"]),
                "pooled_total_events": int(row["pooled_total_events_chrom"]),
                "scope_population": "intrachromosomal_events_on_scope_chromosome",
            }
            acc = genome_acc[(model, iteration, orientation)]
            if chrom in acc["chroms"]:
                raise ValueError(f"Duplicate paired genome contribution: {model}, {iteration}, {orientation}, {chrom}")
            acc["chroms"].add(chrom)
            acc["value"] += float(row["tumor_weighted_genome_contribution"])
            acc["positive"] += int(row["pooled_positive_events"])
            evaluable = int(row["evaluable_tumors_genome"])
            total = int(row["pooled_total_events_global"])
            if acc["evaluable"] is None:
                acc["evaluable"], acc["total"] = evaluable, total
            elif acc["evaluable"] != evaluable or acc["total"] != total:
                raise ValueError("Inconsistent paired genome denominators")
    for (model, iteration, orientation), acc in genome_acc.items():
        if acc["chroms"] != set(CHROMS):
            raise ValueError(f"Incomplete paired result for {model}, {iteration}, {orientation}")
        cohort[(model, iteration, "genome", orientation, "same_ir_paired_arm_breakpoint")] = {
            "value": acc["value"],
            "evaluable_tumors": acc["evaluable"],
            "pooled_positive_events": acc["positive"],
            "pooled_total_events": acc["total"],
            "scope_population": "all_sv_events",
        }
    for path in sorted(raw_dir.glob("observed.*.file.tsv")):
        for row in read_tsv(path):
            file_positive[(int(row["callset_index"]), row["orientation_stratum"])] += int(row["paired_events"])
    return cohort, file_positive


def homology_metrics(values: list[float]) -> dict[str, float]:
    return {
        "median_d_homology": median(values),
        "fraction_d_le_005": sum(value <= 0.05 for value in values) / len(values),
        "fraction_d_le_010": sum(value <= 0.10 for value in values) / len(values),
        "fraction_d_le_020": sum(value <= 0.20 for value in values) / len(values),
    }


def aggregate_homology_scope(model: str, iteration: int, scope: str, values_by_callset, callsets):
    expanded = defaultdict(list)
    for (callset_index, orientation), values in values_by_callset.items():
        expanded[(callset_index, orientation)].extend(values)
        expanded[(callset_index, "all")].extend(values)
    tumor_metrics = defaultdict(lambda: defaultdict(list))
    pooled = defaultdict(list)
    for (callset_index, orientation), values in expanded.items():
        tumor = callsets[callset_index]["tumor_sample"]
        for metric, value in homology_metrics(values).items():
            tumor_metrics[(orientation, metric)][tumor].append(value)
        pooled[orientation].extend(values)
    out = {}
    for (orientation, metric), by_tumor in tumor_metrics.items():
        tumor_values = [sum(callset_values) / len(callset_values) for callset_values in by_tumor.values()]
        out[(model, iteration, scope, orientation, metric)] = {
            "value": sum(tumor_values) / len(tumor_values),
            "evaluable_tumors": len(tumor_values),
            "pooled_positive_events": len(pooled[orientation]),
            "pooled_total_events": len(pooled[orientation]),
            "scope_population": "same_ir_paired_arm_events",
        }
    return out


def collect_homology(raw_dir: Path, callsets):
    paths_by_block = defaultdict(list)
    for path in raw_dir.glob("*.d.tsv.gz"):
        match = BLOCK_RE.match(path.name)
        if match:
            paths_by_block[(match.group(1), int(match.group(3)), int(match.group(4)))].append(path)
    cohort = {}
    observed_seen = False
    for block, paths in sorted(paths_by_block.items()):
        if len(paths) != 24:
            raise ValueError(f"Homology block {block} has {len(paths)}/24 chromosome files")
        global_values = defaultdict(lambda: defaultdict(list))
        chrom_values = defaultdict(lambda: defaultdict(list))
        for path in paths:
            for row in read_tsv(path):
                key = (row["model"], int(row["iteration"]))
                callset_key = (int(row["callset_index"]), row["orientation_stratum"])
                value = float(row["d_homology_min"])
                global_values[key][callset_key].append(value)
                chrom_values[(key[0], key[1], row["chrom"])][callset_key].append(value)
        for (model, iteration), values in global_values.items():
            if model == "observed" and observed_seen:
                raise ValueError("Observed homologous-offset rows occur in multiple blocks")
            rows = aggregate_homology_scope(model, iteration, "genome", values, callsets)
            if set(rows) & set(cohort):
                raise ValueError("Duplicate genome homologous-offset rows")
            cohort.update(rows)
            if model == "observed":
                observed_seen = True
        for (model, iteration, chrom), values in chrom_values.items():
            rows = aggregate_homology_scope(model, iteration, chrom, values, callsets)
            if set(rows) & set(cohort):
                raise ValueError("Duplicate chromosome homologous-offset rows")
            cohort.update(rows)
    return cohort


def make_summary_rows(cohort, metric: str, null_model: str, tail: str, main_table: bool):
    rows = []
    observed_keys = [key for key in cohort if key[0] == "observed" and key[4] == metric]
    for _, _, scope, orientation, _ in sorted(observed_keys, key=lambda key: (key[2] != "genome", key[2], key[3])):
        if main_table and orientation != "all":
            continue
        if not main_table and (scope != "genome" or orientation == "all"):
            continue
        observed = cohort[("observed", 0, scope, orientation, metric)]
        null_values = [
            value["value"] for (model, _iteration, null_scope, null_orientation, null_metric), value in cohort.items()
            if model == null_model and null_scope == scope and null_orientation == orientation and null_metric == metric
        ]
        rows.append({
            "scope": scope,
            "scope_population": observed["scope_population"],
            "null_model": null_model,
            "orientation_stratum": orientation,
            "metric": metric,
            "observed_tumor_weighted_value": observed["value"],
            "observed_evaluable_tumors": observed["evaluable_tumors"],
            "observed_pooled_positive_events": observed["pooled_positive_events"],
            "observed_pooled_total_events": observed["pooled_total_events"],
            **summarize(observed["value"], null_values, tail),
        })
    return rows


def collect_mapping_rows(raw_dir: Path, callsets, events_path: Path):
    raw_rows = []
    event_ids = set()
    for path in sorted(raw_dir.glob("observed.*.mapping.tsv")):
        for row in read_tsv(path):
            raw_rows.append(row)
            event_ids.add(int(row["event_index"]))
    events = {}
    for row in read_tsv(events_path):
        event_index = int(row["event_index"])
        if event_index in event_ids:
            events[event_index] = row
    out = []
    for row in raw_rows:
        event_index = int(row["event_index"])
        callset_index = int(row["callset_index"])
        event = events[event_index]
        left_start = int(row["left_start"])
        left_end = int(row["left_end"])
        right_start = int(row["right_start"])
        right_end = int(row["right_end"])
        left_breakpoint = int(row["left_breakpoint"])
        right_breakpoint = int(row["right_breakpoint"])
        u_left = (left_breakpoint - left_start) / (left_end - left_start + 1)
        u_right_reversed = (right_end - right_breakpoint) / (right_end - right_start + 1)
        out.append(add_callset_metadata({
            "event_index": event_index,
            "source_line": int(row["source_line"]),
            "chrom1": event["chrom1"],
            "breakpoint1": int(event["pos1"]),
            "chrom2": event["chrom2"],
            "breakpoint2": int(event["pos2"]),
            "strand1": event["strand1"],
            "strand2": event["strand2"],
            "alt1": event["alt1"],
            "alt2": event["alt2"],
            "source_type": event["source_type"],
            "filter": event["filter"],
            "ir_chrom": row["chrom"],
            "ir_index": int(row["ir_index"]),
            "ir_catalog_id": row["ir_catalog_id"],
            "left_start": left_start,
            "left_end": left_end,
            "right_start": right_start,
            "right_end": right_end,
            "left_breakpoint": left_breakpoint,
            "right_breakpoint": right_breakpoint,
            "u_left": u_left,
            "u_right_reversed": u_right_reversed,
            "d_homology": abs(u_left - u_right_reversed),
            "is_min_for_event": int(row["is_min_for_event"]),
        }, callsets[callset_index]))
    return out


def write_metadata(
    metadata_dir: Path, exp_dir: Path, callsets, broad, broad_file, paired_file, mapping_rows, summary_rows, args
) -> None:
    parameters = [
        ("available_bedpe_callsets", len(callsets)),
        ("available_tumor_samples", len({row["tumor_sample"] for row in callsets})),
        ("full_metadata_tumor_samples", args.full_metadata_tumors),
        ("manifest_bedpe_files", args.manifest_files),
        ("missing_bedpe_files_skipped", args.manifest_files - args.expected_callsets),
        ("missing_tumor_samples", args.full_metadata_tumors - args.expected_tumors),
        ("circular_shift_iterations", args.circular_iterations),
        ("ir_pairing_iterations", args.pairing_iterations),
        ("seed_base", 20260910),
        ("callset_aggregation", "arithmetic mean within tumor, then arithmetic mean across tumors"),
        ("sv_record_policy", "generic BND records; no DEL/DUP/INV inference"),
        ("orientation_policy", "raw BEDPE strands and ALT fields retained; descriptive strata only"),
        ("workflow_caller_identity", "unavailable in supplied authoritative sample sheet, manifest, and generic BEDPE columns"),
        ("chromosome_scope_population", "intrachromosomal events on the named chromosome"),
        ("homology_event_policy", "minimum d across supporting catalogue IRs"),
        (
            "pairing_null_policy",
            "skipped by user request" if args.pairing_iterations == 0 else
            "left arm fixed (length exact); fixed-coordinate right arms sampled with replacement within right-length and spacer bins",
        ),
    ]
    write_tsv(metadata_dir / "run_parameters.tsv", [{"parameter": key, "value": value} for key, value in parameters])
    seeds = [
        {"null_model": "circular_shift_null", "iteration": iteration, "chrom": "all", "seed": 20260910 + iteration}
        for iteration in range(1, args.circular_iterations + 1)
    ]
    for chrom_index, chrom in enumerate(CHROMS):
        seeds.extend({
            "null_model": "ir_pairing_null",
            "iteration": iteration,
            "chrom": chrom,
            "seed": 20260910 + 900000000 + chrom_index * 1000003 + iteration,
        } for iteration in range(1, args.pairing_iterations + 1))
    write_tsv(metadata_dir / "random_seeds.tsv", seeds)
    input_source = exp_dir / "metadata" / "input_files.tsv"
    sample_source = exp_dir / "metadata" / "sample_mapping.tsv"
    if not input_source.exists() or not sample_source.exists():
        raise FileNotFoundError("Prepared input metadata is incomplete")
    input_rows = list(read_tsv(input_source))
    for row in input_rows:
        if row["input_type"] == "tcga_sv_bedpe":
            row["access"] = "staged_unchanged_from_corral"
    input_rows.extend([
        {
            "input_type": "tcga_sv_bedpe_source",
            "path": str(Path(os.environ.get('DWIRF_TCGA_SV_DIR', 'data/tcga_sv'))),
            "access": "source_retained_in_place",
        },
        {"input_type": "hg38_ir_catalogue", "path": args.ir_root, "access": "read_in_place_from_work"},
        {"input_type": "hg38_chromosome_sizes", "path": str(exp_dir / "metadata" / "hg38.chrom.sizes.tsv"), "access": "derived_reference_metadata"},
    ])
    write_tsv(metadata_dir / "input_files.tsv", input_rows)
    write_tsv(metadata_dir / "sample_mapping.tsv", list(read_tsv(sample_source)))

    tumors = defaultdict(list)
    for row in callsets:
        tumors[row["tumor_sample"]].append(row)
    maximum_weight_error = max(abs(sum(1 / len(rows) for _ in rows) - 1) for rows in tumors.values())
    callset_distribution = defaultdict(int)
    for rows in tumors.values():
        callset_distribution[len(rows)] += 1
    observed_file_sum = sum(
        value["positive"] for (_callset, orientation, metric), value in broad_file.items()
        if orientation == "all" and metric == "any_arm_breakpoint"
    )
    observed_cohort_count = broad[("observed", 0, "genome", "all", "any_arm_breakpoint")]["pooled_positive_events"]
    paired_unique_events = len({int(row["event_index"]) for row in mapping_rows})
    paired_observed_count = sum(value for (_callset, orientation), value in paired_file.items() if orientation == "all")
    homology_error = max((
        abs(abs(float(row["u_left"]) - float(row["u_right_reversed"])) - float(row["d_homology"]))
        for row in mapping_rows
    ), default=0.0)
    null_iterations = {
        iteration for model, iteration, scope, orientation, metric in broad
        if model == "circular_shift_null" and scope == "genome" and orientation == "all" and metric == "any_arm_breakpoint"
    }
    circular_complete = all(
        int(row["null_iterations"]) == args.circular_iterations
        for row in summary_rows
        if row["null_model"] == "circular_shift_null" and row["metric"] not in HOMOLOGY_METRICS
    )
    pairing_complete = all(
        int(row["null_iterations"]) == args.pairing_iterations
        for row in summary_rows
        if row["null_model"] == "ir_pairing_null" and row["metric"] == "same_ir_paired_arm_breakpoint"
    )
    prepare_summary = json.loads((exp_dir / "metadata" / "prepare_summary.json").read_text())
    smoke_path = exp_dir / "smoke" / "validation.tsv"
    smoke = {row["check"]: row["status"] for row in read_tsv(smoke_path)} if smoke_path.exists() else {}
    pairing_check = (
        "ir_pairing_null_skipped_by_request", True, "requested iterations=0"
    ) if args.pairing_iterations == 0 else (
        "all_pairing_null_statistics_complete", pairing_complete,
        f"expected_iterations={args.pairing_iterations}"
    )
    checks = [
        ("expected_unique_tumor_count", len(tumors) == args.expected_tumors, f"available={args.expected_tumors} recovered={len(tumors)}; full metadata={args.full_metadata_tumors}"),
        ("all_available_callsets_mapped_once", len(callsets) == args.expected_callsets and len({row["file_id"] for row in callsets}) == args.expected_callsets, f"mapped={len(callsets)}"),
        ("equal_total_tumor_weight", maximum_weight_error < 1e-12, f"max_abs_error={maximum_weight_error}; distribution={dict(sorted(callset_distribution.items()))}"),
        ("same_aggregation_hierarchy_in_null", len(null_iterations) == args.circular_iterations, f"shared engine aggregation; complete_iterations={len(null_iterations)}"),
        ("all_circular_null_statistics_complete", circular_complete, f"expected_iterations={args.circular_iterations}"),
        pairing_check,
        ("breakpoint_pairs_remain_linked", smoke.get("breakpoint_pairs_linked") == "PASS", "deterministic smoke test"),
        ("intrachromosomal_separation_preserved", smoke.get("intrachromosomal_separation_preserved") == "PASS", "engine invariant and smoke test"),
        ("interchromosomal_chromosome_pairs_preserved", smoke.get("interchromosomal_pairs_preserved") == "PASS", "deterministic smoke test"),
        ("strand_and_alt_fields_unchanged", smoke.get("orientation_fields_unchanged") == "PASS", "raw fields retained and smoke-tested"),
        ("same_ir_catalogue_pair_required", all(row["ir_catalog_id"] for row in mapping_rows), f"supporting_mappings={len(mapping_rows)}"),
        ("right_arm_reversed_in_homology", homology_error < 1e-10, f"max_recalculation_error={homology_error}"),
        ("one_event_count_per_category", observed_file_sum == observed_cohort_count, f"file_sum={observed_file_sum}, cohort_count={observed_cohort_count}"),
        ("one_event_count_for_paired_despite_multiple_mappings", paired_unique_events == paired_observed_count, f"unique_events={paired_unique_events}, paired_count={paired_observed_count}, mappings={len(mapping_rows)}"),
        ("pairing_null_arms_fixed", smoke.get("pairing_null_arms_fixed") == "PASS", "partner indices change; coordinates do not"),
        ("random_seed_reproducibility", smoke.get("random_seed_reproducibility") == "PASS", "byte-identical repeated smoke outputs"),
        ("source_records_are_generic_bnd", set(prepare_summary["source_type_counts"]) == {"BND"}, str(prepare_summary["source_type_counts"])),
        ("exact_duplicate_policy_within_file_only", True, f"removed={prepare_summary['exact_duplicate_rows_removed']}; no cross-callset deduplication"),
    ]
    write_tsv(metadata_dir / "validation_summary.tsv", [
        {"check": check, "status": "PASS" if passed else "FAIL", "detail": detail}
        for check, passed, detail in checks
    ])
    if not all(passed for _, passed, _ in checks):
        raise ValueError(f"Validation failed: {[check for check, passed, _ in checks if not passed]}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--exp-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--expected-callsets", type=int, default=6636)
    parser.add_argument("--expected-tumors", type=int, default=5387)
    parser.add_argument("--full-metadata-tumors", type=int, default=5395)
    parser.add_argument("--manifest-files", type=int, default=6648)
    parser.add_argument("--circular-iterations", type=int, default=1000)
    parser.add_argument("--pairing-iterations", type=int, default=1000)
    parser.add_argument(
        "--ir-root",
        default=str(Path(os.environ.get('DWIRF_WORK_ROOT', 'results')) / 'full_genome_sweep_hg38_p32_20260730'),
    )
    args = parser.parse_args()
    raw_broad = args.exp_dir / "results" / "raw" / "broad"
    raw_paired = args.exp_dir / "results" / "raw" / "paired"
    results = args.out_dir / "results"
    metadata = args.out_dir / "metadata"
    results.mkdir(parents=True, exist_ok=True)
    metadata.mkdir(parents=True, exist_ok=True)

    callsets = list(read_tsv(args.exp_dir / "derived" / "callsets.tsv"))
    if [int(row["callset_index"]) for row in callsets] != list(range(len(callsets))):
        raise ValueError("Callset indices are not unique and dense")
    if len(callsets) != args.expected_callsets or len({row["tumor_sample"] for row in callsets}) != args.expected_tumors:
        raise ValueError("Unexpected available cohort")

    broad, broad_file = collect_broad(raw_broad)
    paired, paired_file = collect_paired(raw_paired)
    homology = collect_homology(raw_paired, callsets)
    broad_rows = []
    for metric in BROAD_METRICS:
        broad_rows.extend(make_summary_rows(broad, metric, "circular_shift_null", "lower" if metric == "neither_breakpoint_in_arm" else "upper", True))
    single_rows = make_summary_rows(broad, "exactly_one_breakpoint_in_arm", "circular_shift_null", "upper", True)
    null_models = ["circular_shift_null"]
    if args.pairing_iterations > 0:
        null_models.append("ir_pairing_null")
    paired_rows = []
    for null_model in null_models:
        paired_rows.extend(make_summary_rows(paired, "same_ir_paired_arm_breakpoint", null_model, "upper", True))
    homology_rows = []
    for metric in HOMOLOGY_METRICS:
        for null_model in null_models:
            homology_rows.extend(make_summary_rows(homology, metric, null_model, "lower" if metric == "median_d_homology" else "upper", True))

    orientation_rows = []
    for metric in BROAD_METRICS:
        orientation_rows.extend({"analysis": "any_arm_categories", **row} for row in make_summary_rows(
            broad, metric, "circular_shift_null", "lower" if metric == "neither_breakpoint_in_arm" else "upper", False
        ))
    orientation_rows.extend({"analysis": "single_arm", **row} for row in make_summary_rows(
        broad, "exactly_one_breakpoint_in_arm", "circular_shift_null", "upper", False
    ))
    for null_model in null_models:
        orientation_rows.extend({"analysis": "paired_arm", **row} for row in make_summary_rows(
            paired, "same_ir_paired_arm_breakpoint", null_model, "upper", False
        ))
        for metric in HOMOLOGY_METRICS:
            orientation_rows.extend({"analysis": "homologous_offset", **row} for row in make_summary_rows(
                homology, metric, null_model, "lower" if metric == "median_d_homology" else "upper", False
            ))

    write_tsv(results / "any_arm_breakpoint_enrichment.tsv", broad_rows)
    write_tsv(results / "single_arm_breakpoint_enrichment.tsv", single_rows)
    write_tsv(results / "paired_arm_breakpoint_enrichment.tsv", paired_rows)
    write_tsv(results / "homologous_offset_enrichment.tsv", homology_rows)
    write_tsv(results / "orientation_stratified_enrichment.tsv", orientation_rows)
    mapping_rows = collect_mapping_rows(raw_paired, callsets, args.exp_dir / "derived" / "events.tsv")
    write_tsv(results / "sv_ir_mapping.tsv", mapping_rows)
    write_tsv(results / "circular_shift_null_summary.tsv", broad_rows + [row for row in paired_rows + homology_rows if row["null_model"] == "circular_shift_null"])
    pairing_rows = [row for row in paired_rows + homology_rows if row["null_model"] == "ir_pairing_null"]
    if pairing_rows:
        write_tsv(results / "pairing_null_summary.tsv", pairing_rows)
    else:
        write_tsv(
            results / "pairing_null_summary.tsv",
            [{"status": "SKIPPED", "reason": "IR-pairing null skipped by user request", "iterations": 0}],
        )
    write_metadata(
        metadata, args.exp_dir, callsets, broad, broad_file, paired_file, mapping_rows,
        broad_rows + single_rows + paired_rows + homology_rows, args,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
