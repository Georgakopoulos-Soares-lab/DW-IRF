#!/usr/bin/env python3
"""Build a one-row-per-size-bin summary from long-form enrichment results."""

from __future__ import annotations

import argparse
import csv
import gzip
import statistics
from collections import defaultdict
from pathlib import Path


ORDER = ["50_999bp", "1kb_9999bp", "10kb_99999bp", "100kb_999999bp", "ge_1Mb"]


def read(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--experiment-dir", required=True, type=Path)
    args = parser.parse_args()
    source = read(args.experiment_dir / "results" / "inversion_size_stratified_enrichment.tsv")
    lookup = {(row["size_bin"], row["metric"]): row for row in source}
    rows = []
    for label in ORDER:
        any_row = lookup[(label, "any_arm")]
        both_row = lookup[(label, "both_arm")]
        same_row = lookup[(label, "same_ir_paired_arm")]
        median_row = lookup[(label, "median_d")]
        d05_row = lookup[(label, "fraction_d_le_0.05")]
        rows.append(
            {
                "size_bin": label,
                "N_inversions": any_row["pooled_denominator"],
                "N_individuals": any_row["individuals_contributing_observed"],
                "any_arm_observed": any_row["observed_value"],
                "any_arm_null_mean": any_row["null_mean"],
                "any_arm_OE": any_row["observed_over_null_mean"],
                "any_arm_empirical_p": any_row["empirical_p"],
                "both_arm_observed": both_row["observed_value"],
                "both_arm_null_mean": both_row["null_mean"],
                "both_arm_OE": both_row["observed_over_null_mean"],
                "both_arm_empirical_p": both_row["empirical_p"],
                "same_IR_observed": same_row["observed_value"],
                "same_IR_null_mean": same_row["null_mean"],
                "same_IR_OE": same_row["observed_over_null_mean"],
                "same_IR_empirical_p": same_row["empirical_p"],
                "N_same_IR_observed": same_row["pooled_positive"],
                "median_d_observed": median_row["observed_value"],
                "median_d_null_mean": median_row["null_mean"],
                "median_d_lower_tail_p": median_row["empirical_p"],
                "fraction_d05_observed": d05_row["observed_value"],
                "fraction_d05_null_mean": d05_row["null_mean"],
                "fraction_d05_empirical_p": d05_row["empirical_p"],
                "N_individuals_with_same_IR": median_row["individuals_contributing_observed"],
            }
        )
    output = args.experiment_dir / "results" / "inversion_size_summary.tsv"
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    same_ir_counts: dict[str, list[int]] = defaultdict(list)
    homology_contributors: dict[str, list[int]] = defaultdict(list)
    null_path = args.experiment_dir / "null" / "circular_shift_null_iterations.tsv.gz"
    with gzip.open(null_path, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            label = row["size_bin"]
            if row["scope"] != "genome" or label not in ORDER:
                continue
            if row["metric"] == "same_ir_paired_arm":
                same_ir_counts[label].append(int(row["pooled_positive"]))
            elif row["metric"] == "median_d" and row["cohort_value"] != "nan":
                homology_contributors[label].append(int(row["individuals_contributing"]))

    support_rows = []
    for label in ORDER:
        counts = same_ir_counts[label]
        contributors = homology_contributors[label]
        support_rows.append(
            {
                "size_bin": label,
                "null_iterations": len(counts),
                "mean_same_IR_events_per_iteration": sum(counts) / len(counts),
                "median_same_IR_events_per_iteration": statistics.median(counts),
                "iterations_with_zero_same_IR_events": sum(value == 0 for value in counts),
                "iterations_with_defined_homology": len(contributors),
                "mean_individuals_when_homology_defined": (
                    sum(contributors) / len(contributors) if contributors else "NA"
                ),
                "median_individuals_when_homology_defined": (
                    statistics.median(contributors) if contributors else "NA"
                ),
            }
        )
    support_output = args.experiment_dir / "results" / "homology_null_support_by_size.tsv"
    with support_output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(support_rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(support_rows)


if __name__ == "__main__":
    main()
