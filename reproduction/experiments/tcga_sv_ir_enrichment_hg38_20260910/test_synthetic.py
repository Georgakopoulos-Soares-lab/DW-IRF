#!/usr/bin/env python3
"""Deterministic integration test for tumor weighting and paired-arm geometry."""

from __future__ import annotations

import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> int:
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix="sv_ir_test_") as tmp_name:
        tmp = Path(tmp_name)
        binaries = []
        for index, engine in enumerate(("sv_ir_broad", "sv_ir_paired"), start=1):
            if len(sys.argv) > index:
                binaries.append(Path(sys.argv[index]).resolve())
                continue
            binary = tmp / engine
            subprocess.run(
                [os.environ.get("CXX", "c++"), "-std=c++17", "-O2", root / f"{engine}.cpp", "-o", binary],
                check=True,
            )
            binaries.append(binary)
        broad_bin, paired_bin = binaries
        union = tmp / "union"
        for chrom in CHROMS:
            body = "chrom\tstart\tend\n"
            if chrom == "chr1":
                body += "chr1\t100\t199\nchr1\t400\t499\n"
            write(union / f"{chrom}.ir_arm_union.tsv", body)
        write(tmp / "chrom.sizes.tsv", "".join(f"{chrom}\t1000\n" for chrom in CHROMS))

        count_columns = "\t".join(
            f"events_{relation}_{orient}"
            for relation in ("intra", "inter")
            for orient in ("++", "+-", "-+", "--", "unknown")
        )
        write(
            tmp / "callsets.tsv",
            "callset_index\tfile_id\tfilename\ttumor_index\ttumor_sample\tnormal_sample\t"
            "case_id\tproject_id\ttumor_tissue_type\tnormal_tissue_type\t"
            "tumor_descriptor\tnormal_descriptor\ttumor_specimen_type\tnormal_specimen_type\t"
            f"manifest_md5\tmanifest_size_bytes\tcallsets_for_tumor\tevents_all\t{count_columns}\n"
            "0\tf0\tf0.bedpe\t0\tt0\tn0\tc0\tp0\tTumor\tNormal\tPrimary\tNot Applicable\tSolid Tissue\tBlood\tm0\t1\t2\t2\t0\t2\t0\t0\t0\t0\t0\t0\t0\t0\n"
            "1\tf1\tf1.bedpe\t0\tt0\tn0\tc0\tp0\tTumor\tNormal\tPrimary\tNot Applicable\tSolid Tissue\tBlood\tm1\t1\t2\t2\t0\t2\t0\t0\t0\t0\t0\t0\t0\t0\n"
            "2\tf2\tf2.bedpe\t1\tt1\tn1\tc1\tp0\tTumor\tNormal\tPrimary\tNot Applicable\tSolid Tissue\tBlood\tm2\t1\t1\t3\t0\t2\t0\t0\t0\t1\t0\t0\t0\t0\n",
        )
        header = "event_index\tcallset_index\tsource_line\tchrom1\tpos1\tchrom2\tpos2\tstrand1\tstrand2\talt1\talt2\torientation\tchrom_relation\tsource_type\tfilter\n"
        event_lines = [
            "0\t0\t2\tchr1\t110\tchr1\t300\t+\t-\tA[chr1:300[\t]chr1:110]T\t+-\tintra\tBND\tPASS\n",
            "1\t0\t3\tchr1\t600\tchr1\t700\t+\t-\tA[chr1:700[\t]chr1:600]T\t+-\tintra\tBND\tPASS\n",
            "2\t1\t2\tchr1\t600\tchr1\t700\t+\t-\tA[chr1:700[\t]chr1:600]T\t+-\tintra\tBND\tPASS\n",
            "3\t1\t3\tchr1\t700\tchr1\t800\t+\t-\tA[chr1:800[\t]chr1:700]T\t+-\tintra\tBND\tPASS\n",
            "4\t2\t2\tchr1\t120\tchr1\t480\t+\t-\tA[chr1:480[\t]chr1:120]T\t+-\tintra\tBND\tPASS\n",
            "5\t2\t3\tchr1\t130\tchr1\t490\t+\t-\tA[chr1:490[\t]chr1:130]T\t+-\tintra\tBND\tPASS\n",
            "6\t2\t4\tchr1\t150\tchr2\t200\t+\t+\tA]chr2:200]\tT]chr1:150]\t++\tinter\tBND\tPASS\n",
        ]
        write(tmp / "events.tsv", header + "".join(event_lines))
        write(tmp / "chr1.events.tsv", header + "".join(event_lines[:6]))
        write(
            tmp / "ir" / "chr1" / "tables" / "all_arm1000_contained_filtered_compact.tsv",
            "raw_call_id\tD\tW\tinterval_size\tchrom\tleft_start\tleft_end\tright_start\tright_end\n"
            "ir0\t300\t100\t100\tchr1\t100\t199\t400\t499\n",
        )

        subprocess.run(
            [
                broad_bin, "--events", tmp / "events.tsv", "--callsets", tmp / "callsets.tsv",
                "--union-dir", union, "--chrom-sizes", tmp / "chrom.sizes.tsv", "--out", tmp / "broad.tsv",
                "--file-observed-out", tmp / "broad.file.tsv", "--observed",
            ],
            check=True,
        )
        broad = rows(tmp / "broad.tsv")
        any_all = next(r for r in broad if r["metric"] == "any_arm_breakpoint" and r["orientation_stratum"] == "all")
        if abs(float(any_all["tumor_weighted_value"]) - 0.625) > 1e-12:
            raise AssertionError(any_all)
        any_inter = next(
            r for r in broad
            if r["metric"] == "any_arm_breakpoint" and r["orientation_stratum"] == "interchromosomal"
        )
        if abs(float(any_inter["tumor_weighted_value"]) - 1.0) > 1e-12:
            raise AssertionError(any_inter)

        subprocess.run(
            [
                paired_bin, "--events", tmp / "chr1.events.tsv", "--callsets", tmp / "callsets.tsv",
                "--ir-root", tmp / "ir", "--chrom-sizes", tmp / "chrom.sizes.tsv", "--chrom", "chr1",
                "--stats-out", tmp / "paired.tsv", "--d-out", tmp / "d.tsv", "--mapping-out", tmp / "mapping.tsv",
                "--file-observed-out", tmp / "paired.file.tsv", "--observed",
            ],
            check=True,
        )
        paired = rows(tmp / "paired.tsv")
        paired_all = next(r for r in paired if r["orientation_stratum"] == "all")
        if abs(float(paired_all["tumor_weighted_genome_contribution"]) - (1 / 3)) > 1e-6:
            raise AssertionError(paired_all)
        d_values = sorted(float(r["d_homology_min"]) for r in rows(tmp / "d.tsv"))
        if len(d_values) != 2 or abs(d_values[0] - 0.01) > 1e-12 or abs(d_values[1] - 0.21) > 1e-12:
            raise AssertionError(d_values)
        if len(rows(tmp / "mapping.tsv")) != 2:
            raise AssertionError("Expected two observed event-IR mappings")
        if any(not row["alt1"] or not row["alt2"] for row in rows(tmp / "mapping.tsv")):
            raise AssertionError("Expected raw ALT fields in every mapping")
    print("synthetic integration test: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
