#!/usr/bin/env python3
"""Inspect authoritative PAV inversion representation before cohort analysis."""

from __future__ import annotations

import argparse
import collections
import gzip
import json
import re
from pathlib import Path


AUTOSOMES = {f"chr{i}" for i in range(1, 23)}


def parse_info(text: str) -> dict[str, str]:
    return dict(item.split("=", 1) for item in text.split(";") if "=" in item)


def parse_gt(fmt: str, sample: str) -> str:
    keys = fmt.split(":")
    values = sample.split(":")
    try:
        index = keys.index("GT")
    except ValueError:
        return "MISSING_GT_FIELD"
    return values[index] if index < len(values) else "MISSING_GT_VALUE"


def nonreference(gt: str) -> bool:
    return any(token not in {"", ".", "0"} for token in gt.replace("|", "/").split("/"))


def inspect(path: Path) -> dict[str, object]:
    result: dict[str, object] = {
        "path": str(path),
        "records": 0,
        "inversions": 0,
        "autosomal_inversions": 0,
        "pass_autosomal_inversions": 0,
        "pass_nonreference_autosomal_inversions": 0,
        "end_present": 0,
        "positive_svlen": 0,
        "nonpositive_svlen": 0,
        "id_start_matches_pos_plus_1": 0,
        "inner_ref_outer_span_matches": 0,
        "inner_ref_parseable": 0,
    }
    filters = collections.Counter()
    genotypes = collections.Counter()
    call_sources = collections.Counter()
    lengths = []
    samples = []
    contigs = {}
    examples = []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("##contig=<ID="):
                match = re.match(r"##contig=<ID=([^,>]+),length=([0-9]+)", line)
                if match and match.group(1) in AUTOSOMES:
                    contigs[match.group(1)] = int(match.group(2))
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            if line.startswith("#"):
                continue
            result["records"] += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                raise ValueError(f"Malformed VCF record in {path}")
            chrom, pos_text, record_id, ref, alt, _qual, filt, info_text, fmt, sample_text = fields[:10]
            info = parse_info(info_text)
            if info.get("SVTYPE") != "INV":
                continue
            result["inversions"] += 1
            if chrom not in AUTOSOMES:
                continue
            result["autosomal_inversions"] += 1
            filters[filt] += 1
            gt = parse_gt(fmt, sample_text)
            genotypes[gt] += 1
            for source in info.get("CALL_SOURCE", "").split(","):
                if source:
                    call_sources[source] += 1
            if filt != "PASS":
                continue
            result["pass_autosomal_inversions"] += 1
            if not nonreference(gt):
                continue
            result["pass_nonreference_autosomal_inversions"] += 1
            if "END" in info:
                result["end_present"] += 1
            svlen = int(info["SVLEN"].split(",")[0])
            lengths.append(svlen)
            if svlen > 0:
                result["positive_svlen"] += 1
            else:
                result["nonpositive_svlen"] += 1
            id_match = re.match(r"^(.+)-([0-9]+)-INV-([0-9]+)(?:_.+)?$", record_id)
            if id_match and int(id_match.group(2)) == int(pos_text) + 1:
                result["id_start_matches_pos_plus_1"] += 1
            for inner_ref in info.get("INNER_REF", "").split(","):
                match = re.match(r"^([^:]+):([0-9]+)-([0-9]+)$", inner_ref)
                if not match:
                    continue
                result["inner_ref_parseable"] += 1
                inner_start, inner_end = int(match.group(2)), int(match.group(3))
                if inner_start == int(pos_text) + 1 and inner_end == int(pos_text) + svlen:
                    result["inner_ref_outer_span_matches"] += 1
            if len(examples) < 8:
                examples.append(
                    {
                        "chrom": chrom,
                        "POS_1based_anchor": int(pos_text),
                        "ID": record_id,
                        "REF": ref,
                        "ALT": alt,
                        "FILTER": filt,
                        "SVTYPE": info.get("SVTYPE"),
                        "SVLEN": svlen,
                        "END": info.get("END", "absent"),
                        "INNER_REF": info.get("INNER_REF", ""),
                        "GT": gt,
                        "breakpoint1_0based": int(pos_text),
                        "breakpoint2_0based": int(pos_text) + svlen,
                    }
                )
    result["samples"] = samples
    result["autosome_contig_count"] = len(contigs)
    result["filters"] = dict(filters)
    result["genotypes"] = dict(genotypes)
    result["call_sources"] = dict(call_sources)
    result["length_min"] = min(lengths) if lengths else None
    result["length_max"] = max(lengths) if lengths else None
    result["lengths_ge_1kb"] = sum(value >= 1_000 for value in lengths)
    result["lengths_ge_10kb"] = sum(value >= 10_000 for value in lengths)
    result["lengths_ge_100kb"] = sum(value >= 100_000 for value in lengths)
    result["lengths_ge_1Mb"] = sum(value >= 1_000_000 for value in lengths)
    result["examples"] = examples
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("vcf", nargs="+", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    payload = {"files": [inspect(path) for path in args.vcf]}
    text = json.dumps(payload, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
