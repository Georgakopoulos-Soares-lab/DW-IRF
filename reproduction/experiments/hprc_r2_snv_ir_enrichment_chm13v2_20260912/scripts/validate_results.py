#!/usr/bin/env python3
"""Independently validate final HPRC2 SNV enrichment outputs."""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def close(left: float, right: float, tolerance: float = 1e-10) -> bool:
    return math.isclose(left, right, rel_tol=tolerance, abs_tol=tolerance)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--experiment-dir", required=True, type=Path)
    args = parser.parse_args()
    exp = args.experiment_dir
    checks: list[tuple[str, bool, str]] = []

    samples = read_tsv(exp / "metadata" / "samples_used.tsv")
    primary = [row for row in samples if row["primary_cohort"] == "yes"]
    checks.append(("indexed_callset_count", len(samples) == 231, str(len(samples))))
    checks.append(("primary_individual_count", len(primary) == 230, str(len(primary))))

    downloads = read_tsv(exp / "metadata" / "download_status.tsv")
    checks.append(("primary_download_count", len(downloads) == 690, str(len(downloads))))
    failed_downloads = [row for row in downloads if row["status"] != "downloaded"]
    checks.append(("download_failures", not failed_downloads, str(len(failed_downloads))))

    preprocessing = read_tsv(exp / "metadata" / "preprocessing_summary.tsv")
    checks.append(("preprocessed_sample_count", len(preprocessing) == 230, str(len(preprocessing))))
    checks.append(
        (
            "vcf_contig_sizes",
            all(row["contig_sizes_match"] == "yes" for row in preprocessing),
            "all sample VCF headers match CHM13v2",
        )
    )

    sample_index = read_tsv(exp / "metadata" / "preprocessed_sample_index.tsv")
    sample_chrom_keys = [(row["sample_id"], row["chrom"]) for row in sample_index]
    checks.append(("sample_chrom_index_rows", len(sample_index) == 230 * 22, str(len(sample_index))))
    checks.append(("sample_chrom_index_unique", len(sample_chrom_keys) == len(set(sample_chrom_keys)), "no duplicates"))

    per_sample = read_tsv(exp / "results" / "per_sample_snv_ir_statistics.tsv")
    genome_samples = [row for row in per_sample if row["scope"] == "genomewide"]
    checks.append(("genomewide_sample_rows", len(genome_samples) == 230, str(len(genome_samples))))
    weight_sum = sum(float(row["equal_individual_weight"]) for row in genome_samples)
    checks.append(("equal_weight_sum", close(weight_sum, 1.0), f"{weight_sum:.17g}"))
    checks.append(
        (
            "equal_weight_values",
            all(close(float(row["equal_individual_weight"]), 1 / 230) for row in genome_samples),
            "each row is 1/230",
        )
    )

    genome = read_tsv(exp / "results" / "genomewide_snv_ir_enrichment.tsv")[0]
    observed_mean = sum(float(row["enrichment"]) for row in genome_samples) / len(genome_samples)
    checks.append(
        (
            "observed_individual_mean_reproduced",
            close(observed_mean, float(genome["enrichment_individual_mean"])),
            f"recomputed={observed_mean:.12g}",
        )
    )
    retained = sum(int(row["snv_positions_retained"]) for row in preprocessing)
    per_sample_total = sum(int(row["snvs_ir"]) + int(row["snvs_nonir"]) for row in genome_samples)
    checks.append(("retained_snv_total_reproduced", retained == per_sample_total, f"{retained}"))

    genome_null = read_tsv(exp / "null" / "genomewide_null_summary.tsv")
    chromosome_null = read_tsv(exp / "null" / "chromosome_null_summary.tsv")
    checks.append(("genomewide_null_iterations", len(genome_null) == 1000, str(len(genome_null))))
    counts = Counter(row["chrom"] for row in chromosome_null)
    checks.append(
        (
            "chromosome_null_iterations",
            len(counts) == 22 and all(value == 1000 for value in counts.values()),
            ";".join(f"{chrom}:{counts[chrom]}" for chrom in sorted(counts)),
        )
    )

    null_values = [float(row["enrichment_individual_mean"]) for row in genome_null]
    observed = float(genome["enrichment_individual_mean"])
    upper = (1 + sum(value >= observed for value in null_values)) / 1001
    lower = (1 + sum(value <= observed for value in null_values)) / 1001
    checks.append(("empirical_upper_p_reproduced", close(upper, float(genome["empirical_p_upper"])), f"{upper}"))
    checks.append(("empirical_lower_p_reproduced", close(lower, float(genome["empirical_p_lower"])), f"{lower}"))

    output = exp / "metadata" / "postrun_validation.tsv"
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["check", "status", "detail"])
        for name, passed, detail in checks:
            writer.writerow([name, "PASS" if passed else "FAIL", detail])

    failed = [name for name, passed, _detail in checks if not passed]
    print(f"Validation checks: {len(checks)}; failures: {len(failed)}")
    if failed:
        raise SystemExit("Failed checks: " + ", ".join(failed))


if __name__ == "__main__":
    main()
