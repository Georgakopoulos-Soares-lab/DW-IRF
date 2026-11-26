#!/usr/bin/env python3
"""Export retained DW-IRF catalogues as two-arm BED12 records."""

from __future__ import annotations

import argparse
import csv
import io
import tarfile
from pathlib import Path
from typing import Iterable, TextIO


CATALOG_NAME = "all_arm1000_contained_filtered_compact.tsv"
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def write_catalog(rows: Iterable[dict[str, str]], output: TextIO) -> int:
    """Write one two-block BED12 feature per retained IR."""
    count = 0
    for row in rows:
        chrom = row["chrom"]
        left_start = int(row["left_start"])
        left_end = int(row["left_end"])
        right_start = int(row["right_start"])
        right_end = int(row["right_end"])

        chrom_start = left_start - 1
        chrom_end = right_end
        left_size = left_end - left_start + 1
        right_size = right_end - right_start + 1
        right_offset = right_start - left_start
        identity_score = max(0, min(1000, round(float(row["identity"]) * 10)))
        name = f"{chrom}|{row['raw_call_id']}"

        output.write(
            "\t".join(
                (
                    chrom,
                    str(chrom_start),
                    str(chrom_end),
                    name,
                    str(identity_score),
                    ".",
                    str(chrom_start),
                    str(chrom_end),
                    "0",
                    "2",
                    f"{left_size},{right_size}",
                    f"0,{right_offset}",
                )
            )
            + "\n"
        )
        count += 1
    return count


def export_directory(input_dir: Path, output_path: Path) -> int:
    count = 0
    with output_path.open("w") as output:
        for chrom in CHROMS:
            path = input_dir / chrom / "tables" / CATALOG_NAME
            with path.open(newline="") as handle:
                count += write_catalog(csv.DictReader(handle, delimiter="\t"), output)
    return count


def export_archive(input_archive: Path, output_path: Path, prefix: str) -> int:
    count = 0
    with tarfile.open(input_archive, "r:gz") as archive, output_path.open("w") as output:
        for chrom in CHROMS:
            member_name = f"{prefix}/{chrom}/tables/{CATALOG_NAME}"
            member = archive.extractfile(member_name)
            if member is None:
                raise FileNotFoundError(member_name)
            with io.TextIOWrapper(member, encoding="utf-8", newline="") as handle:
                count += write_catalog(csv.DictReader(handle, delimiter="\t"), output)
    return count


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input-dir", type=Path)
    source.add_argument("--input-archive", type=Path)
    parser.add_argument("--archive-prefix", default="dup_cache_only")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.input_dir:
        count = export_directory(args.input_dir, args.output)
    else:
        count = export_archive(args.input_archive, args.output, args.archive_prefix)
    print(f"Wrote {count:,} IRs to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
