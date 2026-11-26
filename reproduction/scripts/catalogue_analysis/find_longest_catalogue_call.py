#!/usr/bin/env python3
"""Report the retained DW-IRF call with the greatest mean arm length."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path


OUTPUT_COLUMNS = [
    "species",
    "assembly",
    "chromosome",
    "left_start",
    "left_end",
    "right_start",
    "right_end",
    "arm_len_left",
    "arm_len_right",
    "min_arm_len",
    "mean_arm_len",
    "spacer_len",
    "identity",
    "indel_pct",
    "score",
    "raw_call_id",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--species", required=True)
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--catalogue", type=Path, action="append", required=True)
    parser.add_argument("--header", action="store_true")
    return parser.parse_args()


def longest_row(path: Path) -> dict[str, str] | None:
    reader_command = ["zstdcat", str(path)] if path.suffix == ".zst" else ["cat", str(path)]
    awk_program = r'''
BEGIN { FS=OFS="\t" }
NR == 1 {
  header=$0
  for (i=1; i<=NF; i++) col[$i]=i
  if (!("mean_arm_len" in col)) { print "missing mean_arm_len" > "/dev/stderr"; exit 2 }
  next
}
$(col["mean_arm_len"])+0 > best {
  best=$(col["mean_arm_len"])+0
  row=$0
}
END { print header; print row }
'''
    reader = subprocess.Popen(reader_command, stdout=subprocess.PIPE, text=True)
    assert reader.stdout is not None
    result = subprocess.run(
        ["awk", awk_program],
        stdin=reader.stdout,
        capture_output=True,
        text=True,
        check=False,
    )
    reader.stdout.close()
    reader_status = reader.wait()
    if reader_status or result.returncode:
        raise RuntimeError(
            f"Could not scan {path}: reader={reader_status}, awk={result.returncode}: "
            f"{result.stderr.strip()}"
        )
    lines = result.stdout.rstrip("\n").splitlines()
    if len(lines) == 1:
        return None
    if len(lines) != 2:
        raise ValueError(f"Expected header and maximum row from {path}, found {len(lines)} lines")
    return dict(zip(lines[0].split("\t"), lines[1].split("\t")))


def main() -> None:
    args = parse_args()
    candidates = [row for path in args.catalogue if (row := longest_row(path)) is not None]
    if not candidates:
        raise ValueError("No retained calls were found in the supplied catalogues")
    best = max(candidates, key=lambda row: float(row["mean_arm_len"]))
    output = {
        "species": args.species,
        "assembly": args.assembly,
        "chromosome": best["chrom"],
        **{column: best[column] for column in OUTPUT_COLUMNS[3:]},
    }
    writer = csv.DictWriter(sys.stdout, fieldnames=OUTPUT_COLUMNS, delimiter="\t", lineterminator="\n")
    if args.header:
        writer.writeheader()
    writer.writerow(output)


if __name__ == "__main__":
    main()
