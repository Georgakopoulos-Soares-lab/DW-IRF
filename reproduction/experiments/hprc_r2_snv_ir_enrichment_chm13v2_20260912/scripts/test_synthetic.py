#!/usr/bin/env python3
"""Small dependency-light regression tests for filtering and interval kernels."""

from __future__ import annotations

import gzip
import tempfile
from pathlib import Path

import numpy as np

from preprocess_callsets import AMBIGUOUS_CLASS, CLASS_TO_CODE, process_sample
from run_enrichment import (
    build_callable_prefix,
    callable_bp_in_intervals,
    shift_union,
    snv_counts_in_intervals,
)


def test_preprocessing(root: Path) -> None:
    bed = root / "sample.bed"
    bed.write_text("chr1\t0\t5\n")
    vcf = root / "sample.vcf.gz"
    lines = [
        "##fileformat=VCFv4.2\n",
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
        "##contig=<ID=chr1,length=10>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n",
        "chr1\t2\t.\tA\tG\t.\tPASS\t.\tGT\t1|0\n",
        "chr1\t3\t.\tC\tA\t.\tq10\t.\tGT\t1|0\n",
        "chr1\t4\t.\tC\tA\t.\tPASS\t.\tGT\t1|0\n",
        "chr1\t4\t.\tC\tG\t.\tPASS\t.\tGT\t1|0\n",
        "chr1\t5\t.\tC\tCA\t.\tPASS\t.\tGT\t1|0\n",
        "chr1\t6\t.\tG\tA\t.\tPASS\t.\tGT\t1|0\n",
        "chr1\t7\t.\tC\tT\t.\tPASS\t.\tGT\t0|0\n",
    ]
    with gzip.open(vcf, "wt") as handle:
        handle.writelines(lines)
    result = process_sample("SAMPLE", str(vcf), str(bed), str(root / "out"), {"chr1": 10})
    assert result["snv_positions_retained"] == 2
    assert result["snv_positions_outside_callable"] == 1
    assert result["duplicate_snv_records_collapsed"] == 1
    positions = np.fromfile(result["positions_path"], dtype="<u4")
    classes = np.fromfile(result["classes_path"], dtype="u1")
    assert positions.tolist() == [1, 3]
    assert classes.tolist() == [CLASS_TO_CODE["T>C"], AMBIGUOUS_CLASS]


def test_intervals() -> None:
    ir = np.asarray([[1, 4], [7, 9]], dtype=np.int64)
    shifted = shift_union(ir, 3, 10)
    assert shifted.tolist() == [[0, 2], [4, 7]]
    assert int(np.sum(shifted[:, 1] - shifted[:, 0])) == 5

    positions = np.asarray([0, 2, 4, 8], dtype=np.uint32)
    prefix = np.asarray([[0], [1], [2], [3], [4]], dtype=np.uint32)
    assert int(snv_counts_in_intervals(positions, prefix, ir)[0]) == 2

    callable_data = {"SAMPLE": {"chr1": [(0, 5), (7, 10)]}}
    boundaries, states, callable_prefix = build_callable_prefix(
        ["SAMPLE"], callable_data, "chr1", 10
    )
    assert int(callable_bp_in_intervals(boundaries, states, callable_prefix, ir)[0]) == 5


def main() -> None:
    with tempfile.TemporaryDirectory() as temp_dir:
        test_preprocessing(Path(temp_dir))
    test_intervals()
    print("synthetic tests passed")


if __name__ == "__main__":
    main()
