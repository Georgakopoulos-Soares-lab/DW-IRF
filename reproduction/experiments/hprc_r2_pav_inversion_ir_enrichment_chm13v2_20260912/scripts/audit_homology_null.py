#!/usr/bin/env python3
"""Recompute homology null statistics from retained event-level null matches."""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


GROUPS = (
    "all_ge_50bp", "all_ge_1kb", "50_999bp", "1kb_9999bp",
    "10kb_99999bp", "100kb_999999bp", "ge_1Mb",
)
METRICS = ("median_d", "fraction_d_le_0.05", "fraction_d_le_0.10", "fraction_d_le_0.20")


def groups_for(size_bin: str, span: int) -> tuple[str, ...]:
    groups = ["all_ge_50bp", size_bin]
    if span >= 1_000:
        groups.insert(1, "all_ge_1kb")
    return tuple(groups)


def sample_metrics(values: dict[tuple[int, str, str], list[float]], iterations: range):
    result: dict[tuple[int, str, str], float] = {}
    contributors: Counter[tuple[int, str]] = Counter()
    keys_by_iteration_group: dict[tuple[int, str], list[tuple[int, str, str]]] = defaultdict(list)
    for key in values:
        iteration, _sample, group = key
        keys_by_iteration_group[(iteration, group)].append(key)
    for iteration in iterations:
        for group in GROUPS:
            per_metric: dict[str, list[float]] = defaultdict(list)
            for key in keys_by_iteration_group[(iteration, group)]:
                ds = values[key]
                per_metric["median_d"].append(statistics.median(ds))
                per_metric["fraction_d_le_0.05"].append(sum(d <= 0.05 for d in ds) / len(ds))
                per_metric["fraction_d_le_0.10"].append(sum(d <= 0.10 for d in ds) / len(ds))
                per_metric["fraction_d_le_0.20"].append(sum(d <= 0.20 for d in ds) / len(ds))
            for metric, data in per_metric.items():
                result[(iteration, group, metric)] = statistics.fmean(data)
                contributors[(iteration, group)] = len(data)
    return result, contributors


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--experiment-dir", required=True, type=Path)
    parser.add_argument("--bootstrap-replicates", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=20260912)
    args = parser.parse_args()
    root = args.experiment_dir.resolve()

    total_events = Counter()
    with (root / "compact/cohort_inversions.primary.tsv").open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for group in groups_for(row["size_bin"], int(row["span_bp"])):
                total_events[group] += 1

    observed_min: dict[str, tuple[str, str, int, float]] = {}
    with (root / "results/inversion_ir_mapping.tsv").open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            event_id = row["event_id"]
            value = float(row["d_homology"])
            old = observed_min.get(event_id)
            if old is None or value < old[3]:
                observed_min[event_id] = (row["sample_id"], row["size_bin"], int(row["span_bp"]), value)
    observed_values: dict[tuple[int, str, str], list[float]] = defaultdict(list)
    for sample, size_bin, span, value in observed_min.values():
        for group in groups_for(size_bin, span):
            observed_values[(0, sample, group)].append(float(np.float32(value)))

    null_values: dict[tuple[int, str, str], list[float]] = defaultdict(list)
    null_match_counts = Counter()
    trace = root / "null/same_ir_null_event_matches.tsv.gz"
    with gzip.open(trace, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            iteration = int(row["iteration"])
            sample = row["sample_id"]
            size_bin = row["size_bin"]
            span = int(row["span_bp"])
            value = float(np.float32(float(row["minimum_d_homology"])))
            for group in groups_for(size_bin, span):
                null_values[(iteration, sample, group)].append(value)
                null_match_counts[(iteration, group)] += 1

    observed_stats, observed_contributors = sample_metrics(observed_values, range(1))
    null_stats, _null_contributors = sample_metrics(null_values, range(1, 1001))

    stored = {}
    with gzip.open(root / "null/circular_shift_null_iterations.tsv.gz", "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["scope"] == "genome" and row["metric"] in METRICS and row["cohort_value"] != "nan":
                stored[(int(row["iteration"]), row["size_bin"], row["metric"])] = float(row["cohort_value"])

    rng = np.random.default_rng(args.seed)
    rows = []
    failed = []
    for group in GROUPS:
        observed_same_ir = sum(
            1 for _event, (_sample, size_bin, span, _d) in observed_min.items()
            if group in groups_for(size_bin, span)
        )
        all_match_counts = np.array([null_match_counts[(iteration, group)] for iteration in range(1, 1001)])
        for metric in METRICS:
            values = np.array(
                [null_stats[(iteration, group, metric)] for iteration in range(1, 1001)
                 if (iteration, group, metric) in null_stats],
                dtype=float,
            )
            differences = [
                abs(value - stored[(iteration, group, metric)])
                for (iteration, stored_group, stored_metric), value in null_stats.items()
                if stored_group == group and stored_metric == metric
            ]
            max_difference = max(differences, default=math.nan)
            status = "PASS" if math.isfinite(max_difference) and max_difference <= 1e-12 else "FAIL"
            if status == "FAIL":
                failed.append(f"{group}:{metric}")
            if len(values):
                bootstrap_means = np.mean(
                    rng.choice(values, size=(args.bootstrap_replicates, len(values)), replace=True), axis=1
                )
                predictive = np.quantile(values, [0.025, 0.975])
                mean_ci = np.quantile(bootstrap_means, [0.025, 0.975])
                null_mean = float(np.mean(values))
            else:
                predictive = mean_ci = (math.nan, math.nan)
                null_mean = math.nan
            rows.append(
                {
                    "size_bin": group,
                    "metric": metric,
                    "N_inversions": total_events[group],
                    "N_observed_same_IR_events": observed_same_ir,
                    "N_observed_contributing_individuals": observed_contributors[(0, group)],
                    "null_same_IR_event_matches_across_1000": int(np.sum(all_match_counts)),
                    "mean_null_same_IR_events_per_iteration": float(np.mean(all_match_counts)),
                    "null_iterations_with_defined_statistic": len(values),
                    "null_mean": null_mean,
                    "null_predictive_2.5": predictive[0],
                    "null_predictive_97.5": predictive[1],
                    "null_mean_MC_CI_2.5": mean_ci[0],
                    "null_mean_MC_CI_97.5": mean_ci[1],
                    "maximum_recalculation_difference": max_difference,
                    "recalculation_status": status,
                }
            )

    output = root / "results/homology_null_interval_audit.tsv"
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {output}; rows={len(rows)}; failures={len(failed)}")
    if failed:
        raise SystemExit("Aggregate mismatches: " + ", ".join(failed))


if __name__ == "__main__":
    main()
