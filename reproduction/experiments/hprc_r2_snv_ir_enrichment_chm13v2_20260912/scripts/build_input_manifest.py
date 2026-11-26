#!/usr/bin/env python3
"""Build the HPRC2 CHM13v2 input manifest from the release indexes."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


REFERENCE = "CHM13v2"
PRIMARY_EXCLUSIONS = {
    "HG002": "release-provided benchmark sample; not one of the HPRC2 cohort individuals",
}


def https_url(s3_uri: str) -> str:
    prefix = "s3://human-pangenomics/"
    if not s3_uri.startswith(prefix):
        raise ValueError(f"Unexpected bucket URI: {s3_uri}")
    return "https://human-pangenomics.s3.amazonaws.com/" + s3_uri[len(prefix) :]


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--merged-index", required=True, type=Path)
    parser.add_argument("--variant-index", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument(
        "--include-benchmark-hg002",
        action="store_true",
        help="Include the extra HG002 benchmark in the primary cohort.",
    )
    args = parser.parse_args()

    merged = read_rows(args.merged_index)
    variants = read_rows(args.variant_index)

    merged_by_sample: dict[str, dict[str, str]] = {}
    for row in merged:
        if row["reference"] == REFERENCE:
            merged_by_sample.setdefault(row["sample_id"], {})[row["file_type"]] = row["s3_path"]

    bed_by_sample: dict[str, str] = {}
    for row in variants:
        if (
            row["reference"] == REFERENCE
            and row["caller"] == "dipcall"
            and row["file_type"] == "BED"
        ):
            bed_by_sample[row["sample_id"]] = row["s3_path"]

    indexed_samples = sorted(merged_by_sample)
    missing_vcf = [sample for sample in indexed_samples if "VCF" not in merged_by_sample[sample]]
    missing_tbi = [sample for sample in indexed_samples if "TBI" not in merged_by_sample[sample]]
    missing_bed = [sample for sample in indexed_samples if sample not in bed_by_sample]
    if missing_vcf or missing_tbi or missing_bed:
        raise SystemExit(
            f"Incomplete indexed inputs: VCF={missing_vcf}, TBI={missing_tbi}, BED={missing_bed}"
        )

    primary_samples = [
        sample
        for sample in indexed_samples
        if args.include_benchmark_hg002 or sample not in PRIMARY_EXCLUSIONS
    ]

    args.output_dir.mkdir(parents=True, exist_ok=True)
    sample_path = args.output_dir / "samples_used.tsv"
    with sample_path.open("w", newline="") as handle:
        fields = ["sample_id", "primary_cohort", "role", "exclusion_reason"]
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for sample in indexed_samples:
            excluded = sample not in primary_samples
            writer.writerow(
                {
                    "sample_id": sample,
                    "primary_cohort": "no" if excluded else "yes",
                    "role": "benchmark" if sample == "HG002" else "HPRC2 individual",
                    "exclusion_reason": PRIMARY_EXCLUSIONS.get(sample, "") if excluded else "",
                }
            )

    input_path = args.output_dir / "input_files.tsv"
    with input_path.open("w", newline="") as handle:
        fields = [
            "sample_id",
            "primary_cohort",
            "data_type",
            "reference",
            "s3_uri",
            "https_url",
            "relative_path",
        ]
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for sample in indexed_samples:
            is_primary = "yes" if sample in primary_samples else "no"
            entries = (
                ("merged_vcf", merged_by_sample[sample]["VCF"]),
                ("merged_vcf_tbi", merged_by_sample[sample]["TBI"]),
                ("dipcall_confident_bed", bed_by_sample[sample]),
            )
            for data_type, uri in entries:
                writer.writerow(
                    {
                        "sample_id": sample,
                        "primary_cohort": is_primary,
                        "data_type": data_type,
                        "reference": REFERENCE,
                        "s3_uri": uri,
                        "https_url": https_url(uri),
                        "relative_path": f"{sample}/{Path(uri).name}",
                    }
                )

    print(f"Indexed merged callsets: {len(indexed_samples)}")
    print(f"Primary HPRC2 cohort: {len(primary_samples)}")
    print(f"Manifest files: {len(indexed_samples) * 3}")


if __name__ == "__main__":
    main()
