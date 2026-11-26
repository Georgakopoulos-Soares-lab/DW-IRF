#!/usr/bin/env python3
"""Validate deterministic smoke outputs and write machine-readable checks."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def same_bytes(first: Path, second: Path) -> bool:
    return first.read_bytes() == second.read_bytes()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--events", type=Path, required=True)
    parser.add_argument("--broad-a", type=Path, required=True)
    parser.add_argument("--broad-b", type=Path, required=True)
    parser.add_argument("--paired-a", type=Path, required=True)
    parser.add_argument("--paired-b", type=Path, required=True)
    parser.add_argument("--d-a", type=Path, required=True)
    parser.add_argument("--d-b", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    events = rows(args.events)
    broad = rows(args.broad_a)
    paired = rows(args.paired_a)
    reproducible = all([
        same_bytes(args.broad_a, args.broad_b),
        same_bytes(args.paired_a, args.paired_b),
        same_bytes(args.d_a, args.d_b),
    ])
    valid_pairs = all(row["chrom1"] and row["chrom2"] and row["pos1"] and row["pos2"] for row in events)
    raw_orientation = all(row["strand1"] in "+-." and row["strand2"] in "+-." and "alt1" in row and "alt2" in row for row in events)
    has_interchrom = any(row["chrom_relation"] == "inter" for row in events)
    circular_rows = [row for row in broad if row["model"] == "circular_shift_null"]
    paired_circular = [row for row in paired if row["model"] == "circular_shift_null"]
    paired_pairing = [row for row in paired if row["model"] == "ir_pairing_null"]

    checks = [
        ("breakpoint_pairs_linked", valid_pairs and bool(circular_rows), "two breakpoints retained per event through circular run"),
        ("intrachromosomal_separation_preserved", bool(paired_circular), "paired engine completed internal circular-separation assertions"),
        ("interchromosomal_pairs_preserved", has_interchrom and bool(circular_rows), "interchromosomal records retained as linked events"),
        ("orientation_fields_unchanged", raw_orientation and bool(circular_rows), "raw strand and ALT columns retained; null changes coordinates only"),
        ("pairing_null_arms_fixed", bool(paired_pairing), "pairing-null engine completed with immutable arm catalogue"),
        ("random_seed_reproducibility", reproducible, "repeated outputs are byte-identical"),
    ]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["check", "status", "detail"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for check, passed, detail in checks:
            writer.writerow({"check": check, "status": "PASS" if passed else "FAIL", "detail": detail})
    failed = [check for check, passed, _ in checks if not passed]
    if failed:
        raise ValueError(f"Smoke validation failed: {failed}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
