#!/usr/bin/env python3
"""Build the 231-individual CHM13v2 PAV/input manifest from official HPRC2 indexes."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def https_url(s3_uri: str) -> str:
    prefix = "s3://human-pangenomics/"
    if not s3_uri.startswith(prefix):
        raise ValueError(f"Unexpected bucket URI: {s3_uri}")
    return "https://human-pangenomics.s3.amazonaws.com/" + s3_uri[len(prefix) :]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant-index", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    by_sample: dict[str, dict[str, str]] = {}
    with args.variant_index.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row["reference"] != "CHM13v2":
                continue
            sample = row["sample_id"]
            if row["caller"] == "PAV" and row["file_type"] in {"VCF", "TBI"}:
                by_sample.setdefault(sample, {})[f"pav_{row['file_type'].lower()}_s3"] = row["s3_path"]
            if row["caller"] == "dipcall" and row["file_type"] == "BED":
                by_sample.setdefault(sample, {})["confident_bed_s3"] = row["s3_path"]
    by_sample.pop("HG002", None)
    if len(by_sample) != 231:
        raise SystemExit(f"Expected 231 non-benchmark HPRC2 samples, found {len(by_sample)}")
    required = {"pav_vcf_s3", "pav_tbi_s3", "confident_bed_s3"}
    incomplete = {sample: sorted(required - set(values)) for sample, values in by_sample.items() if required - set(values)}
    if incomplete:
        raise SystemExit(f"Incomplete samples: {incomplete}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "sample_id", "reference", "caller", "cohort_role",
        "pav_vcf_s3", "pav_vcf_https", "pav_tbi_s3", "pav_tbi_https",
        "confident_bed_s3", "confident_bed_https",
    ]
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for sample in sorted(by_sample):
            values = by_sample[sample]
            writer.writerow(
                {
                    "sample_id": sample,
                    "reference": "CHM13v2",
                    "caller": "PAV",
                    "cohort_role": "HPRC2 individual",
                    **values,
                    "pav_vcf_https": https_url(values["pav_vcf_s3"]),
                    "pav_tbi_https": https_url(values["pav_tbi_s3"]),
                    "confident_bed_https": https_url(values["confident_bed_s3"]),
                }
            )


if __name__ == "__main__":
    main()
