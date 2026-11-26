#!/usr/bin/env python3
"""Synthetic test for BEDPE parsing, duplicate removal, and sample mapping."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> int:
    script = Path(__file__).resolve().parent / "prepare_sv_inputs.py"
    with tempfile.TemporaryDirectory(prefix="sv_ir_prepare_test_") as tmp_name:
        tmp = Path(tmp_name)
        raw = tmp / "raw"
        header = (
            "#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\t"
            "type\tfilter\tname1\tref1\talt1\tname2\tref2\talt2\tinfo1\tinfo2\tformat\tnormal\ttumor\n"
        )
        record1 = (
            "chr1\t99\t99\tchr1\t199\t199\te1\t10\t-\t+\tBND\tPASS\ta\tA\t]chr1:200]A\t"
            "b\tT\tT[chr1:100[\tSVTYPE=BND;POS=100\tSVTYPE=BND;POS=200\tGT\t0/0\t0/1\n"
        )
        record2 = (
            "chr2\t300\t300\tchr3\t400\t400\te2\t20\t+\t-\tBND\tPASS\tc\tC\tC[chr3:401[\t"
            "d\tG\t]chr2:300]G\tSVTYPE=BND;POS=300\tSVTYPE=BND;POS=401\tGT\t0/0\t0/1\n"
        )
        write(raw / "id1" / "one.bedpe", header + record1 + record1)
        write(raw / "id2" / "two.bedpe", header + record2)
        write(
            tmp / "manifest.tsv",
            "id\tfilename\tmd5\tsize\tstate\n"
            "id1\tone.bedpe\tm1\t100\treleased\n"
            "id2\ttwo.bedpe\tm2\t200\treleased\n",
        )
        sample_header = (
            "File ID\tFile Name\tData Category\tData Type\tProject ID\tCase ID\tSample ID\tTissue Type\t"
            "Tumor Descriptor\tSpecimen Type\tPreservation Method\n"
        )
        sample_body = (
            "id1\tone.bedpe\tSV\tRearrangement\tTCGA-X\tCASE-1, CASE-1\tNORMAL-1, TUMOR-1\t"
            "Normal, Tumor\tNot Applicable, Primary\tBlood, Solid Tissue\tUnknown, Unknown\n"
            "id2\ttwo.bedpe\tSV\tRearrangement\tTCGA-X\tCASE-1, CASE-1\tNORMAL-1, TUMOR-1\t"
            "Normal, Tumor\tNot Applicable, Primary\tBlood, Solid Tissue\tUnknown, Unknown\n"
        )
        write(tmp / "samples.tsv", sample_header + sample_body)
        out = tmp / "out"
        subprocess.run([
            sys.executable, script,
            "--sv-dir", raw,
            "--manifest", tmp / "manifest.tsv",
            "--sample-sheet", tmp / "samples.tsv",
            "--out-dir", out,
            "--expected-files", "2",
            "--expected-tumors", "1",
        ], check=True)
        events = rows(out / "derived" / "events.tsv")
        mapping = rows(out / "metadata" / "sample_mapping.tsv")
        summary = json.loads((out / "metadata" / "prepare_summary.json").read_text())
        if len(events) != 2 or summary["exact_duplicate_rows_removed"] != 1:
            raise AssertionError(summary)
        if events[0]["alt1"] != "]chr1:200]A" or events[0]["orientation"] != "-+":
            raise AssertionError(events[0])
        if len(mapping) != 2 or mapping[0]["tumor_sample"] != "TUMOR-1" or mapping[0]["normal_sample"] != "NORMAL-1":
            raise AssertionError(mapping)
        if any(row["callsets_for_tumor"] != "2" for row in mapping):
            raise AssertionError(mapping)
    print("synthetic preparation test: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
