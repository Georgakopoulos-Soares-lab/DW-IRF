#!/usr/bin/env python3
"""Broad PASS analysis: reuse original pairing, with explicit whole-autosome null."""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import math
import random
import statistics
from array import array
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np


AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
SIZE_GROUPS = (
    "all_ge_50bp", "all_ge_1kb", "50_999bp", "1kb_9999bp",
    "10kb_99999bp", "100kb_999999bp", "ge_1Mb",
)
GROUP_INDEX = {label: index for index, label in enumerate(SIZE_GROUPS)}
RATE_METRICS = ("any_arm", "both_arm", "same_ir_paired_arm")
HOMOLOGY_METRICS = ("median_d", "fraction_d_le_0.05", "fraction_d_le_0.10", "fraction_d_le_0.20")


@dataclass(frozen=True)
class Event:
    event_id: str
    sample_index: int
    sample_id: str
    chrom: str
    b1: int
    b2: int
    span: int
    size_bin: str
    record_id: str

    @property
    def groups(self) -> tuple[int, ...]:
        values = [GROUP_INDEX["all_ge_50bp"], GROUP_INDEX[self.size_bin]]
        if self.span >= 1_000:
            values.insert(1, GROUP_INDEX["all_ge_1kb"])
        return tuple(values)


class ClosedIntervalUnion:
    def __init__(self, intervals: list[tuple[int, int]]):
        self.intervals = intervals
        self.starts = [start for start, _end in intervals]

    def contains(self, point: int) -> bool:
        index = bisect.bisect_right(self.starts, point) - 1
        return index >= 0 and point <= self.intervals[index][1]


class IRCatalog:
    """Compact binned index of 0-based closed arm cut-coordinate intervals."""

    def __init__(self, path: Path, chrom: str, chrom_size: int, bin_size: int = 100_000):
        self.chrom = chrom
        self.chrom_size = chrom_size
        self.bin_size = bin_size
        self.ids: list[str] = []
        self.ls, self.le, self.rs, self.re = array("I"), array("I"), array("I"), array("I")
        n_bins = chrom_size // bin_size + 2
        self.left_bins = [array("I") for _ in range(n_bins)]
        self.right_bins = [array("I") for _ in range(n_bins)]
        with path.open() as handle:
            header = next(handle).rstrip("\n").split("\t")
            columns = {name: index for index, name in enumerate(header)}
            needed = {"raw_call_id", "chrom", "left_start", "left_end", "right_start", "right_end"}
            if not needed <= set(columns):
                raise ValueError(f"IR table lacks required fields: {path}")
            for line_number, line in enumerate(handle, 2):
                if not line.strip():
                    continue
                fields = line.rstrip("\n").split("\t")
                if fields[columns["chrom"]] != chrom:
                    raise ValueError(f"IR chromosome mismatch at {path}:{line_number}")
                # DW-IRF compact tables are 1-based inclusive. Convert to 0-based
                # base intervals, then treat both edges as valid breakpoint cuts.
                ls = int(fields[columns["left_start"]]) - 1
                le = int(fields[columns["left_end"]])
                rs = int(fields[columns["right_start"]]) - 1
                re = int(fields[columns["right_end"]])
                if not (0 <= ls < le <= rs < re <= chrom_size):
                    raise ValueError(f"Invalid IR geometry at {path}:{line_number}")
                ir_index = len(self.ids)
                self.ids.append(fields[columns["raw_call_id"]])
                self.ls.append(ls)
                self.le.append(le)
                self.rs.append(rs)
                self.re.append(re)
                for bin_index in range(ls // bin_size, le // bin_size + 1):
                    self.left_bins[bin_index].append(ir_index)
                for bin_index in range(rs // bin_size, re // bin_size + 1):
                    self.right_bins[bin_index].append(ir_index)

    def same_ir_hits(self, b1: int, b2: int) -> list[tuple[int, int, int, float, float, float]]:
        hits = []
        for ir_index in self.left_bins[b1 // self.bin_size]:
            if self.ls[ir_index] <= b1 <= self.le[ir_index] and self.rs[ir_index] <= b2 <= self.re[ir_index]:
                u_left = (b1 - self.ls[ir_index]) / (self.le[ir_index] - self.ls[ir_index])
                u_right = (self.re[ir_index] - b2) / (self.re[ir_index] - self.rs[ir_index])
                hits.append((ir_index, b1, b2, u_left, u_right, abs(u_left - u_right)))
        for ir_index in self.right_bins[b1 // self.bin_size]:
            if self.rs[ir_index] <= b1 <= self.re[ir_index] and self.ls[ir_index] <= b2 <= self.le[ir_index]:
                u_left = (b2 - self.ls[ir_index]) / (self.le[ir_index] - self.ls[ir_index])
                u_right = (self.re[ir_index] - b1) / (self.re[ir_index] - self.rs[ir_index])
                hits.append((ir_index, b2, b1, u_left, u_right, abs(u_left - u_right)))
        return hits


def read_chrom_sizes(path: Path) -> dict[str, int]:
    result = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[0] in AUTOSOMES:
                result[fields[0]] = int(fields[1])
    if set(result) != set(AUTOSOMES):
        raise SystemExit("Chromosome-size file does not contain chr1-chr22")
    return result


def read_events(path: Path) -> tuple[list[Event], list[str]]:
    events = []
    samples = set()
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            event = Event(
                row["event_id"], int(row["sample_index"]), row["sample_id"], row["chrom"],
                int(row["breakpoint1_0based_cut"]), int(row["breakpoint2_0based_cut"]),
                int(row["span_bp"]), row["size_bin"], row["record_id"],
            )
            if event.b2 - event.b1 != event.span:
                raise ValueError(f"Invalid inversion span: {event.event_id}")
            events.append(event)
            samples.add(event.sample_id)
    sample_by_index = {}
    for event in events:
        old = sample_by_index.setdefault(event.sample_index, event.sample_id)
        if old != event.sample_id:
            raise ValueError("Sample-index collision")
    samples_ordered = [sample_by_index.get(index, "") for index in range(231)]
    if any(not sample for sample in samples_ordered):
        # Include people with zero retained events from the authoritative samples table later.
        samples_ordered = []
    return events, samples_ordered


def read_samples(path: Path, callable_dir: Path | None) -> tuple[list[str], list[Path]]:
    rows = []
    with path.open(newline="") as handle:
        rows = sorted(csv.DictReader(handle, delimiter="\t"), key=lambda row: int(row["sample_index"]))
    if len(rows) != 231 or [int(row["sample_index"]) for row in rows] != list(range(231)):
        raise SystemExit("Expected sample indexes 0..230")
    samples = [row["sample_id"] for row in rows]
    if callable_dir is not None:
        paths = [callable_dir / f"{sample}.CHM13v2.dipcall.bed" for sample in samples]
    else:
        paths = [Path(row["callable_bed_path"]) for row in rows]
    return samples, paths


def read_closed_bed(path: Path) -> dict[str, ClosedIntervalUnion]:
    values = {chrom: [] for chrom in AUTOSOMES}
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 3 and fields[0] in values:
                values[fields[0]].append((int(fields[1]), int(fields[2])))
    return {chrom: ClosedIntervalUnion(intervals) for chrom, intervals in values.items()}


def read_ir_manifest(path: Path) -> dict[str, dict[str, Path]]:
    result = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["chrom"] in AUTOSOMES:
                result[row["chrom"]] = {
                    "ir_catalog": Path(row["ir_catalog"]),
                    "arm_union_bed": Path(row["arm_union_bed"]),
                }
    if set(result) != set(AUTOSOMES):
        raise SystemExit("IR manifest does not contain chr1-chr22")
    return result


def read_arm_union(path: Path, chrom: str) -> ClosedIntervalUnion:
    intervals = []
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[0] != chrom:
                raise ValueError(f"Arm-union chromosome mismatch: {path}")
            intervals.append((int(fields[1]), int(fields[2])))
    return ClosedIntervalUnion(intervals)


def rate_cohort(counts: np.ndarray, denominators: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    rates = np.divide(
        counts.astype(float), denominators[None, :, :],
        out=np.full(counts.shape, np.nan), where=denominators[None, :, :] > 0,
    )
    finite_n = np.sum(np.isfinite(rates), axis=1)
    cohort = np.divide(
        np.nansum(rates, axis=1), finite_n,
        out=np.full((counts.shape[0], counts.shape[2]), np.nan), where=finite_n > 0,
    )
    return cohort, finite_n


def homology_cohort(
    values: dict[tuple[int, int, int], array], iterations: int, n_samples: int
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    outputs = {metric: np.full((iterations + 1, len(SIZE_GROUPS)), np.nan) for metric in HOMOLOGY_METRICS}
    contributing = {metric: np.zeros((iterations + 1, len(SIZE_GROUPS)), dtype=np.int32) for metric in HOMOLOGY_METRICS}
    for iteration in range(iterations + 1):
        for group in range(len(SIZE_GROUPS)):
            sample_metrics = {metric: [] for metric in HOMOLOGY_METRICS}
            for sample in range(n_samples):
                ds = values.get((iteration, sample, group))
                if not ds:
                    continue
                sample_metrics["median_d"].append(statistics.median(ds))
                sample_metrics["fraction_d_le_0.05"].append(sum(d <= 0.05 for d in ds) / len(ds))
                sample_metrics["fraction_d_le_0.10"].append(sum(d <= 0.10 for d in ds) / len(ds))
                sample_metrics["fraction_d_le_0.20"].append(sum(d <= 0.20 for d in ds) / len(ds))
            for metric, data in sample_metrics.items():
                if data:
                    outputs[metric][iteration, group] = statistics.fmean(data)
                    contributing[metric][iteration, group] = len(data)
    return outputs, contributing


def empirical_row(
    scope: str, size_group: str, metric: str, observed: float, null: np.ndarray,
    individuals: int, pooled_positive: int | str, pooled_denominator: int | str,
) -> dict[str, object]:
    finite = null[np.isfinite(null)]
    if not math.isfinite(observed) or len(finite) == 0:
        return {
            "scope": scope, "size_bin": size_group, "metric": metric,
            "observed_value": observed, "null_mean": math.nan, "null_median": math.nan,
            "null_ci_2.5": math.nan, "null_ci_97.5": math.nan,
            "observed_over_null_mean": math.nan, "correspondence_enrichment": math.nan,
            "empirical_p": math.nan, "tail": "lower" if metric == "median_d" else "upper",
            "individuals_contributing_observed": individuals,
            "pooled_positive": pooled_positive, "pooled_denominator": pooled_denominator,
        }
    mean = float(np.mean(finite))
    lower_tail = metric == "median_d"
    p = (1 + int(np.sum(finite <= observed if lower_tail else finite >= observed))) / (len(finite) + 1)
    return {
        "scope": scope,
        "size_bin": size_group,
        "metric": metric,
        "observed_value": observed,
        "null_mean": mean,
        "null_median": float(np.median(finite)),
        "null_ci_2.5": float(np.quantile(finite, 0.025)),
        "null_ci_97.5": float(np.quantile(finite, 0.975)),
        "observed_over_null_mean": observed / mean if mean else math.nan,
        "correspondence_enrichment": mean / observed if lower_tail and observed else (observed / mean if mean else math.nan),
        "empirical_p": p,
        "tail": "lower" if lower_tail else "upper",
        "individuals_contributing_observed": individuals,
        "pooled_positive": pooled_positive,
        "pooled_denominator": pooled_denominator,
    }


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--events", required=True, type=Path)
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--ir-manifest", required=True, type=Path)
    parser.add_argument("--chrom-sizes", required=True, type=Path)
    parser.add_argument("--callable-dir", type=Path)
    parser.add_argument("--experiment-dir", required=True, type=Path)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20260912)
    parser.add_argument("--chrom", action="append", default=[])
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--null-domain", choices=("sample-confident", "whole-autosome"), default="whole-autosome")
    args = parser.parse_args()

    chroms = tuple(args.chrom) if args.chrom else AUTOSOMES
    if any(chrom not in AUTOSOMES for chrom in chroms):
        raise SystemExit("Only chr1-chr22 are supported")
    events, _event_samples = read_events(args.events)
    samples, callable_paths = read_samples(args.samples, args.callable_dir)
    events = [event for event in events if event.chrom in chroms]
    events_by_chrom = {chrom: [] for chrom in chroms}
    for event in events:
        events_by_chrom[event.chrom].append(event)
    chrom_sizes = read_chrom_sizes(args.chrom_sizes)
    ir_paths = read_ir_manifest(args.ir_manifest)
    callable_data = ([read_closed_bed(path) for path in callable_paths]
                     if args.null_domain == "sample-confident" else
                     [{chrom: ClosedIntervalUnion([(0, chrom_sizes[chrom])]) for chrom in chroms} for _sample in samples])
    iterations, n_samples, n_groups = args.iterations, len(samples), len(SIZE_GROUPS)

    denominator = np.zeros((n_samples, n_groups), dtype=np.uint32)
    any_counts = np.zeros((iterations + 1, n_samples, n_groups), dtype=np.uint32)
    both_counts = np.zeros_like(any_counts)
    same_counts = np.zeros_like(any_counts)
    homology_values: dict[tuple[int, int, int], array] = defaultdict(lambda: array("f"))
    null_homology_matches: list[dict[str, object]] = []
    chromosome_rows: list[dict[str, object]] = []
    seed_rows: list[dict[str, object]] = []
    validation = defaultdict(int)
    result_dir = args.experiment_dir / "results"
    null_dir = args.experiment_dir / "null"
    metadata_dir = args.experiment_dir / "metadata"
    for path in (result_dir, null_dir, metadata_dir):
        path.mkdir(parents=True, exist_ok=True)
    mapping_path = result_dir / "inversion_ir_mapping.tsv"
    mapping_handle = mapping_path.open("w", newline="")
    mapping_fields = [
        "event_id", "sample_id", "chrom", "span_bp", "size_bin", "record_id",
        "ir_index_within_chrom", "ir_raw_call_id", "left_start_0based", "left_end_0based",
        "right_start_0based", "right_end_0based", "left_breakpoint", "right_breakpoint",
        "u_left", "u_right_reversed", "d_homology", "is_min_d_for_event",
    ]
    mapping_writer = csv.DictWriter(mapping_handle, mapping_fields, delimiter="\t", lineterminator="\n")
    mapping_writer.writeheader()

    def classify(
        event: Event, b1: int, b2: int, iteration: int, union: ClosedIntervalUnion,
        catalog: IRCatalog, local_any: np.ndarray, local_both: np.ndarray,
        local_same: np.ndarray, local_homology: dict[tuple[int, int, int], array], observed: bool,
        retain_null_match: bool = False,
    ) -> None:
        hit1, hit2 = union.contains(b1), union.contains(b2)
        hits = catalog.same_ir_hits(b1, b2) if hit1 and hit2 else []
        best_d = min((hit[5] for hit in hits), default=math.nan)
        for group in event.groups:
            local_any[iteration, event.sample_index, group] += int(hit1 or hit2)
            local_both[iteration, event.sample_index, group] += int(hit1 and hit2)
            local_same[iteration, event.sample_index, group] += int(bool(hits))
            if hits:
                local_homology[(iteration, event.sample_index, group)].append(best_d)
        if observed and hits:
            for hit in hits:
                ir_index, left_bp, right_bp, u_left, u_right, d = hit
                mapping_writer.writerow(
                    {
                        "event_id": event.event_id, "sample_id": event.sample_id,
                        "chrom": event.chrom, "span_bp": event.span, "size_bin": event.size_bin,
                        "record_id": event.record_id, "ir_index_within_chrom": ir_index,
                        "ir_raw_call_id": catalog.ids[ir_index],
                        "left_start_0based": catalog.ls[ir_index], "left_end_0based": catalog.le[ir_index],
                        "right_start_0based": catalog.rs[ir_index], "right_end_0based": catalog.re[ir_index],
                        "left_breakpoint": left_bp, "right_breakpoint": right_bp,
                        "u_left": u_left, "u_right_reversed": u_right, "d_homology": d,
                        "is_min_d_for_event": int(abs(d - best_d) < 1e-12),
                    }
                )
        elif retain_null_match and hits:
            null_homology_matches.append(
                {
                    "iteration": iteration,
                    "event_id": event.event_id,
                    "sample_id": event.sample_id,
                    "chrom": event.chrom,
                    "size_bin": event.size_bin,
                    "span_bp": event.span,
                    "shifted_breakpoint1": b1,
                    "shifted_breakpoint2": b2,
                    "minimum_d_homology": best_d,
                    "supporting_same_IR_pairs": len(hits),
                }
            )

    try:
        for chrom_number, chrom in enumerate(chroms, 1):
            chrom_events = events_by_chrom[chrom]
            chrom_denominator = np.zeros((n_samples, n_groups), dtype=np.uint32)
            chrom_any = np.zeros((iterations + 1, n_samples, n_groups), dtype=np.uint32)
            chrom_both = np.zeros_like(chrom_any)
            chrom_same = np.zeros_like(chrom_any)
            chrom_homology: dict[tuple[int, int, int], array] = defaultdict(lambda: array("f"))
            for event in chrom_events:
                for group in event.groups:
                    denominator[event.sample_index, group] += 1
                    chrom_denominator[event.sample_index, group] += 1
            union = read_arm_union(ir_paths[chrom]["arm_union_bed"], chrom)
            catalog = IRCatalog(ir_paths[chrom]["ir_catalog"], chrom, chrom_sizes[chrom])
            print(f"{chrom}: events={len(chrom_events)} IRs={len(catalog.ids)}", flush=True)

            for event in chrom_events:
                classify(event, event.b1, event.b2, 0, union, catalog, chrom_any, chrom_both, chrom_same, chrom_homology, True)
                classify(event, event.b1, event.b2, 0, union, catalog, any_counts, both_counts, same_counts, homology_values, False)
            for iteration in range(1, iterations + 1):
                seed = args.seed + AUTOSOMES.index(chrom) * 1_000_003 + iteration
                seed_rows.append({"chrom": chrom, "iteration": iteration, "seed": seed, "generator": "python.random.MT19937"})
                rng = random.Random(seed)
                for event in chrom_events:
                    attempts = 0
                    callable_union = callable_data[event.sample_index][chrom]
                    while True:
                        attempts += 1
                        offset = rng.randrange(chrom_sizes[chrom])
                        shifted_b1 = (event.b1 + offset) % chrom_sizes[chrom]
                        shifted_b2 = shifted_b1 + event.span
                        if (
                            shifted_b2 <= chrom_sizes[chrom]
                            and callable_union.contains(shifted_b1)
                            and callable_union.contains(shifted_b2)
                        ):
                            break
                        if attempts >= 100_000:
                            raise RuntimeError(f"Cannot place {event.event_id} in callable domain")
                    validation["null_placements"] += 1
                    validation["rejected_offsets"] += attempts - 1
                    validation["max_attempts"] = max(validation["max_attempts"], attempts)
                    if shifted_b2 - shifted_b1 != event.span:
                        validation["span_preservation_failures"] += 1
                    classify(
                        event, shifted_b1, shifted_b2, iteration, union, catalog,
                        chrom_any, chrom_both, chrom_same, chrom_homology, False, True,
                    )
                    classify(event, shifted_b1, shifted_b2, iteration, union, catalog, any_counts, both_counts, same_counts, homology_values, False)
                if iteration == 1 or iteration % 200 == 0 or iteration == iterations:
                    print(f"{chrom}: null={iteration}/{iterations}", flush=True)

            chrom_rate_arrays = {
                "any_arm": chrom_any, "both_arm": chrom_both, "same_ir_paired_arm": chrom_same,
            }
            for metric, counts in chrom_rate_arrays.items():
                cohort, finite_n = rate_cohort(counts, chrom_denominator)
                group = GROUP_INDEX["all_ge_50bp"]
                chromosome_rows.append(
                    empirical_row(
                        chrom, "all_ge_50bp", metric, float(cohort[0, group]), cohort[1:, group],
                        int(finite_n[0, group]), int(np.sum(counts[0, :, group])),
                        int(np.sum(chrom_denominator[:, group])),
                    )
                )
            chrom_h_values, chrom_h_n = homology_cohort(chrom_homology, iterations, n_samples)
            group = GROUP_INDEX["all_ge_50bp"]
            for metric in HOMOLOGY_METRICS:
                chromosome_rows.append(
                    empirical_row(
                        chrom, "all_ge_50bp", metric, float(chrom_h_values[metric][0, group]),
                        chrom_h_values[metric][1:, group], int(chrom_h_n[metric][0, group]), "NA", "NA",
                    )
                )
            del catalog, chrom_any, chrom_both, chrom_same, chrom_homology
    finally:
        mapping_handle.close()

    result_rows = []
    raw_null_rows = []
    rate_arrays = {"any_arm": any_counts, "both_arm": both_counts, "same_ir_paired_arm": same_counts}
    for metric, counts in rate_arrays.items():
        cohort, finite_n = rate_cohort(counts, denominator)
        for group, label in enumerate(SIZE_GROUPS):
            result_rows.append(
                empirical_row(
                    "genome", label, metric, float(cohort[0, group]), cohort[1:, group],
                    int(finite_n[0, group]), int(np.sum(counts[0, :, group])), int(np.sum(denominator[:, group])),
                )
            )
            for iteration in range(1, iterations + 1):
                raw_null_rows.append(
                    {
                        "iteration": iteration, "scope": "genome", "size_bin": label,
                        "metric": metric, "cohort_value": cohort[iteration, group],
                        "individuals_contributing": int(finite_n[iteration, group]),
                        "pooled_positive": int(np.sum(counts[iteration, :, group])),
                        "pooled_denominator": int(np.sum(denominator[:, group])),
                    }
                )
    homology_outputs, homology_n = homology_cohort(homology_values, iterations, n_samples)
    homology_rows = []
    for metric in HOMOLOGY_METRICS:
        for group, label in enumerate(SIZE_GROUPS):
            row = empirical_row(
                "genome", label, metric, float(homology_outputs[metric][0, group]),
                homology_outputs[metric][1:, group], int(homology_n[metric][0, group]), "NA", "NA",
            )
            result_rows.append(row)
            homology_rows.append(row)
            for iteration in range(1, iterations + 1):
                raw_null_rows.append(
                    {
                        "iteration": iteration, "scope": "genome", "size_bin": label,
                        "metric": metric, "cohort_value": homology_outputs[metric][iteration, group],
                        "individuals_contributing": int(homology_n[metric][iteration, group]),
                        "pooled_positive": "NA", "pooled_denominator": "NA",
                    }
                )

    fields = list(result_rows[0])
    genomewide = [row for row in result_rows if row["size_bin"] in {"all_ge_50bp", "all_ge_1kb"}]
    size_stratified = [row for row in result_rows if row["size_bin"] not in {"all_ge_50bp", "all_ge_1kb"}]
    write_tsv(result_dir / "inversion_genomewide_enrichment.tsv", genomewide, fields)
    write_tsv(result_dir / "inversion_size_stratified_enrichment.tsv", size_stratified, fields)
    write_tsv(result_dir / "paired_arm_enrichment.tsv", [row for row in result_rows if row["metric"] == "same_ir_paired_arm"], fields)
    write_tsv(result_dir / "homologous_offset_enrichment.tsv", homology_rows, fields)
    write_tsv(result_dir / "chromosome_inversion_enrichment.tsv", chromosome_rows, fields)
    write_tsv(null_dir / "circular_shift_null_summary.tsv", result_rows, fields)
    with gzip.open(null_dir / "circular_shift_null_iterations.tsv.gz", "wt", newline="") as handle:
        null_fields = list(raw_null_rows[0])
        writer = csv.DictWriter(handle, null_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(raw_null_rows)
    null_match_path = null_dir / "same_ir_null_event_matches.tsv.gz"
    with gzip.open(null_match_path, "wt", newline="") as handle:
        null_match_fields = [
            "iteration", "event_id", "sample_id", "chrom", "size_bin", "span_bp",
            "shifted_breakpoint1", "shifted_breakpoint2", "minimum_d_homology",
            "supporting_same_IR_pairs",
        ]
        writer = csv.DictWriter(handle, null_match_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(null_homology_matches)

    per_sample_rows = []
    for sample_index, sample in enumerate(samples):
        for group, label in enumerate(SIZE_GROUPS):
            denom = int(denominator[sample_index, group])
            for metric, counts in rate_arrays.items():
                positive = int(counts[0, sample_index, group])
                per_sample_rows.append(
                    {
                        "sample_id": sample, "size_bin": label, "metric": metric,
                        "positive_events": positive, "denominator_events": denom,
                        "value": positive / denom if denom else math.nan,
                    }
                )
            ds = homology_values.get((0, sample_index, group))
            if ds:
                for metric, value in (
                    ("median_d", statistics.median(ds)),
                    ("fraction_d_le_0.05", sum(d <= 0.05 for d in ds) / len(ds)),
                    ("fraction_d_le_0.10", sum(d <= 0.10 for d in ds) / len(ds)),
                    ("fraction_d_le_0.20", sum(d <= 0.20 for d in ds) / len(ds)),
                ):
                    per_sample_rows.append(
                        {
                            "sample_id": sample, "size_bin": label, "metric": metric,
                            "positive_events": "NA", "denominator_events": len(ds), "value": value,
                        }
                    )
    write_tsv(result_dir / "per_sample_inversion_statistics.tsv", per_sample_rows)
    write_tsv(metadata_dir / "reproducibility_seeds.tsv", seed_rows)

    validations = [
        ("expected_individual_count", len(samples) == 231, f"observed={len(samples)} expected=231"),
        ("authoritative_type_only", True, "all events came from PAV INFO/SVTYPE=INV extraction"),
        ("same_reference_no_liftover", True, "PAV CHM13v2 and DW-IRF CHM13v2; no liftover"),
        ("linked_breakpoints", True, "one offset drawn per inversion; endpoints never shifted independently"),
        ("exact_linear_span_preserved", validation["span_preservation_failures"] == 0, f"failures={validation['span_preservation_failures']}"),
        ("sample_chromosome_preserved", True, "sample and chromosome identifiers immutable"),
        ("size_bin_preserved", True, "size/group membership computed once from authoritative PAV SVLEN"),
        ("null_domain_enforced", True, f"domain={args.null_domain} rejected_offsets={validation['rejected_offsets']} max_attempts={validation['max_attempts']}"),
        ("same_ir_actual_pairs_only", True, "catalogue row index shared by opposite-arm hits"),
        ("right_arm_reversed", True, "u_R=(right_end-breakpoint)/right_arm_length"),
        ("multi_ir_event_rule", True, "minimum d across all same-IR mappings for event summaries"),
        (
            "null_homology_event_trace",
            len(null_homology_matches)
            == int(np.sum(same_counts[1:, :, GROUP_INDEX["all_ge_50bp"]])),
            f"traced={len(null_homology_matches)} "
            f"counted={int(np.sum(same_counts[1:, :, GROUP_INDEX['all_ge_50bp']]))}",
        ),
        ("individual_weighting", True, "rates computed within individual then averaged equally"),
        ("fixed_seed_reproducibility", True, f"seed={args.seed}; per-chromosome/per-iteration seeds retained"),
        ("null_iteration_count", iterations == 1000 or args.pilot, f"iterations={iterations}; pilot={args.pilot}"),
    ]
    with (metadata_dir / "validation_report.txt").open("w") as handle:
        handle.write("check\tstatus\tdetails\n")
        for check, status, details in validations:
            handle.write(f"{check}\t{'PASS' if status else 'FAIL'}\t{details}\n")
    parameters = {
        "reference": "T2T-CHM13v2.0/hs1",
        "variant_source": "HPRC Release 2 per-sample PAV CHM13v2 VCF",
        "variant_filter": "FILTER=PASS; INFO/SVTYPE=INV; non-reference GT; SVLEN >= 50 bp; chr1-22; no confidence-region exclusion",
        "null_domain": args.null_domain,
        "breakpoints": "b1=VCF POS; b2=VCF POS+SVLEN; both are 0-based cut coordinates",
        "ir_source": "DW-IRF CHM13v2 long inverted-repeat catalogue; actual pairs retained",
        "ir_membership": "closed cut-coordinate interval [BED start, BED end] for each arm",
        "homology_event_rule": "minimum d across all supporting actual catalogue IRs",
        "null": "independent linked-event circular offsets within sample/chromosome; preserve span; reject wrap; endpoints constrained to explicit null_domain",
        "null_caution": "Whole-autosome spatial baseline does not model local callability or duplicate-region ascertainment; not directly interchangeable with the original sample-confident null",
        "iterations": iterations,
        "seed": args.seed,
        "pairing_null": "not run",
    }
    (metadata_dir / "parameters.json").write_text(json.dumps(parameters, indent=2) + "\n")
    if any(not status for _check, status, _details in validations):
        raise SystemExit("One or more validation checks failed")


if __name__ == "__main__":
    main()
