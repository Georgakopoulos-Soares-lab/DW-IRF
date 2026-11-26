#!/usr/bin/env python3
"""Incrementally stage PAV VCFs, retain only INV records, and delete full inputs."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
FIELDS = (
    "sample_id", "chrom", "vcf_pos_1based_anchor", "record_id", "ref", "alt",
    "filter", "genotype", "svtype", "svlen", "span_bp", "size_bin",
    "breakpoint1_0based", "breakpoint2_0based", "info_end",
    "hap", "hap_variants", "call_source", "inner_ref", "qry_region", "qry_strand",
    "cov_mean", "cov_prop", "source_vcf_line",
)


def parse_info(text: str) -> dict[str, str]:
    return dict(item.split("=", 1) for item in text.split(";") if "=" in item)


def genotype(fmt: str, sample: str) -> str:
    keys, values = fmt.split(":"), sample.split(":")
    try:
        index = keys.index("GT")
    except ValueError:
        return ""
    return values[index] if index < len(values) else ""


def size_bin(span: int) -> str:
    if span < 1_000:
        return "50_999bp"
    if span < 10_000:
        return "1kb_9999bp"
    if span < 100_000:
        return "10kb_99999bp"
    if span < 1_000_000:
        return "100kb_999999bp"
    return "ge_1Mb"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def download(url: str, destination: Path) -> None:
    partial = destination.with_suffix(destination.suffix + ".part")
    partial.unlink(missing_ok=True)
    subprocess.run(
        ["curl", "-fsSL", "--retry", "5", "--retry-delay", "5", "-o", str(partial), url],
        check=True,
    )
    if partial.stat().st_size == 0:
        raise RuntimeError(f"Downloaded empty object: {url}")
    os.replace(partial, destination)


def extract_sample(row: dict[str, str], stage_dir: Path, output_dir: Path, success_dir: Path) -> dict[str, object]:
    sample = row["sample_id"]
    output_path = output_dir / f"{sample}.pav_inversions.tsv.gz"
    success_path = success_dir / f"{sample}.json"
    if success_path.exists() and output_path.exists():
        payload = json.loads(success_path.read_text())
        if payload.get("output_sha256") == sha256(output_path):
            return {**payload, "status": "previously_completed"}

    sample_stage = stage_dir / sample
    sample_stage.mkdir(parents=True, exist_ok=True)
    vcf_path = sample_stage / f"{sample}.CHM13v2.pav.vcf.gz"
    tbi_path = sample_stage / f"{sample}.CHM13v2.pav.vcf.gz.tbi"
    temp_output = output_path.with_suffix(output_path.suffix + ".part")
    counters: Counter[str] = Counter()
    filters: Counter[str] = Counter()
    genotypes: Counter[str] = Counter()
    size_bins: Counter[str] = Counter()
    try:
        if not vcf_path.exists():
            download(row["pav_vcf_https"], vcf_path)
        if not tbi_path.exists():
            download(row["pav_tbi_https"], tbi_path)
        source_bytes = vcf_path.stat().st_size
        index_bytes = tbi_path.stat().st_size
        if source_bytes < 1_000_000 or index_bytes < 100:
            raise RuntimeError(f"Implausibly small staged PAV input for {sample}")

        output_dir.mkdir(parents=True, exist_ok=True)
        with gzip.open(vcf_path, "rt") as source, gzip.open(temp_output, "wt", newline="") as target:
            writer = csv.DictWriter(target, FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            sample_columns = []
            for line_number, line in enumerate(source, 1):
                if line.startswith("#CHROM"):
                    sample_columns = line.rstrip("\n").split("\t")[9:]
                    continue
                if line.startswith("#"):
                    continue
                counters["source_records"] += 1
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 10:
                    raise ValueError(f"Malformed VCF record at {sample}:{line_number}")
                chrom, pos_text, record_id, ref, alt, _qual, filt, info_text, fmt, sample_value = fields[:10]
                info = parse_info(info_text)
                if info.get("SVTYPE") != "INV":
                    continue
                counters["source_inv_records_all_contigs"] += 1
                if chrom not in AUTOSOMES:
                    continue
                counters["retained_autosomal_inv_records"] += 1
                try:
                    svlen = int(info["SVLEN"].split(",")[0])
                except (KeyError, ValueError):
                    raise ValueError(f"Missing/invalid PAV SVLEN at {sample}:{line_number}")
                if svlen < 50:
                    raise ValueError(f"PAV INV span below 50 bp at {sample}:{line_number}: {svlen}")
                match = re.match(r"^.+-([0-9]+)-INV-([0-9]+)(?:_.+)?$", record_id)
                if not match or int(match.group(1)) != int(pos_text) + 1:
                    raise ValueError(f"Unexpected PAV INV ID/POS convention at {sample}:{line_number}")
                gt = genotype(fmt, sample_value)
                filters[filt] += 1
                genotypes[gt] += 1
                label = size_bin(svlen)
                size_bins[label] += 1
                writer.writerow(
                    {
                        "sample_id": sample,
                        "chrom": chrom,
                        "vcf_pos_1based_anchor": int(pos_text),
                        "record_id": record_id,
                        "ref": ref,
                        "alt": alt,
                        "filter": filt,
                        "genotype": gt,
                        "svtype": "INV",
                        "svlen": svlen,
                        "span_bp": svlen,
                        "size_bin": label,
                        "breakpoint1_0based": int(pos_text),
                        "breakpoint2_0based": int(pos_text) + svlen,
                        "info_end": info.get("END", ""),
                        "hap": info.get("HAP", ""),
                        "hap_variants": info.get("HAP_VARIANTS", ""),
                        "call_source": info.get("CALL_SOURCE", ""),
                        "inner_ref": info.get("INNER_REF", ""),
                        "qry_region": info.get("QRY_REGION", ""),
                        "qry_strand": info.get("QRY_STRAND", ""),
                        "cov_mean": info.get("COV_MEAN", ""),
                        "cov_prop": info.get("COV_PROP", ""),
                        "source_vcf_line": line_number,
                    }
                )
        if sample_columns != [sample]:
            raise ValueError(f"VCF sample column mismatch for {sample}: {sample_columns}")
        if counters["retained_autosomal_inv_records"] != sum(filters.values()):
            raise AssertionError(f"Extraction-count mismatch for {sample}")
        os.replace(temp_output, output_path)
        with gzip.open(output_path, "rt") as handle:
            output_rows = sum(1 for _line in handle) - 1
        if output_rows != counters["retained_autosomal_inv_records"]:
            raise AssertionError(f"Output verification mismatch for {sample}")
        payload: dict[str, object] = {
            "sample_id": sample,
            "status": "completed",
            "source_vcf_bytes": source_bytes,
            "source_tbi_bytes": index_bytes,
            "source_records": counters["source_records"],
            "source_inv_records_all_contigs": counters["source_inv_records_all_contigs"],
            "retained_autosomal_inv_records": counters["retained_autosomal_inv_records"],
            "filters": dict(filters),
            "genotypes": dict(genotypes),
            "size_bins": dict(size_bins),
            "output_path": str(output_path),
            "output_bytes": output_path.stat().st_size,
            "output_sha256": sha256(output_path),
            "source_deleted_after_verification": True,
        }
        success_dir.mkdir(parents=True, exist_ok=True)
        success_tmp = success_path.with_suffix(".tmp")
        success_tmp.write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n")
        os.replace(success_tmp, success_path)
        vcf_path.unlink()
        tbi_path.unlink()
        sample_stage.rmdir()
        return payload
    except Exception:
        temp_output.unlink(missing_ok=True)
        raise


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--stage-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--success-dir", required=True, type=Path)
    parser.add_argument("--summary", required=True, type=Path)
    parser.add_argument("--concurrency", type=int, default=6)
    parser.add_argument("--sample", action="append", default=[])
    args = parser.parse_args()
    with args.manifest.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if args.sample:
        wanted = set(args.sample)
        rows = [row for row in rows if row["sample_id"] in wanted]
        missing = wanted - {row["sample_id"] for row in rows}
        if missing:
            raise SystemExit(f"Samples absent from manifest: {sorted(missing)}")
    args.stage_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.success_dir.mkdir(parents=True, exist_ok=True)
    results = []
    print(f"Incrementally extracting {len(rows)} PAV callsets with concurrency={args.concurrency}", flush=True)
    with ProcessPoolExecutor(max_workers=args.concurrency) as pool:
        futures = {
            pool.submit(extract_sample, row, args.stage_dir, args.output_dir, args.success_dir): row["sample_id"]
            for row in rows
        }
        for completed, future in enumerate(as_completed(futures), 1):
            sample = futures[future]
            try:
                results.append(future.result())
            except Exception as error:
                print(f"FAILED sample={sample}: {error}", flush=True)
                raise
            if completed == 1 or completed % 10 == 0 or completed == len(futures):
                print(f"verified_and_reduced={completed}/{len(futures)}", flush=True)
    results.sort(key=lambda row: str(row["sample_id"]))
    fields = [
        "sample_id", "status", "source_vcf_bytes", "source_tbi_bytes", "source_records",
        "source_inv_records_all_contigs", "retained_autosomal_inv_records", "output_path",
        "output_bytes", "output_sha256", "source_deleted_after_verification",
    ]
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    with args.summary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(results)
    remaining = list(args.stage_dir.glob("**/*.vcf.gz")) + list(args.stage_dir.glob("**/*.vcf.gz.tbi"))
    if remaining:
        raise SystemExit(f"Full PAV files remain after successful cohort extraction: {remaining[:10]}")


if __name__ == "__main__":
    main()
