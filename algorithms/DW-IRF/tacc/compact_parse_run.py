#!/usr/bin/env python3
"""Parse one DW-IRF run into coordinate-only TSV output.

This parser intentionally does not preserve raw DW-IRF output lines because
those lines can contain full IR sequences.  The retained table is limited to
positions and compact numeric metadata needed for downstream filtering.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


FIELDS = [
    "raw_call_id",
    "D",
    "W",
    "interval_size",
    "chrom",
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
    "orientation",
    "source_run",
    "source_line_id",
]


def parse_stdout(stdout: Path, out: Path, d: int, w: int, interval_size: int, chrom: str) -> int:
    count = 0
    out.parent.mkdir(parents=True, exist_ok=True)
    with stdout.open(errors="replace") as inp, out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        for line_id, line in enumerate(inp, start=1):
            raw = line.rstrip("\n")
            if not raw or raw.startswith("#"):
                continue
            parts = raw.split()
            if len(parts) < 10:
                continue
            try:
                left_start = int(float(parts[0]))
                left_end = int(float(parts[1]))
                left_len = int(float(parts[2]))
                right_start = int(float(parts[3]))
                right_end = int(float(parts[4]))
                right_len = int(float(parts[5]))
                spacer = int(float(parts[6]))
                identity = float(parts[7])
                indel_pct = float(parts[8])
                score = float(parts[9])
            except ValueError:
                continue
            count += 1
            writer.writerow(
                {
                    "raw_call_id": f"D{d}_LINE{line_id}",
                    "D": d,
                    "W": w,
                    "interval_size": interval_size,
                    "chrom": chrom,
                    "left_start": left_start,
                    "left_end": left_end,
                    "right_start": right_start,
                    "right_end": right_end,
                    "arm_len_left": left_len,
                    "arm_len_right": right_len,
                    "min_arm_len": min(left_len, right_len),
                    "mean_arm_len": f"{((left_len + right_len) / 2.0):.3f}",
                    "spacer_len": spacer,
                    "identity": identity,
                    "indel_pct": indel_pct,
                    "score": score,
                    "orientation": "+/-",
                    "source_run": stdout.parent.name,
                    "source_line_id": line_id,
                }
            )
    return count


def update_metadata(run_dir: Path, count: int, bulky_deleted: bool) -> None:
    path = run_dir / "compact_parse_metadata.json"
    data = {
        "parser": "compact_parse_run.py",
        "parse_mode": "coordinate_only_no_sequences",
        "parsed_call_count": count,
        "bulky_stdout_deleted": bulky_deleted,
        "raw_sequences_retained": False,
        "notes": "parsed_calls.tsv intentionally excludes raw_line/raw_source_file/full IR sequences",
    }
    path.write_text(json.dumps(data, indent=2) + "\n")
    (run_dir / "parsed_call_count.txt").write_text(f"{count}\n")
    (run_dir / "compact_parse_mode.txt").write_text("coordinate_only_no_sequences\n")


def delete_bulky_files(run_dir: Path) -> bool:
    deleted_any = False
    for path in [run_dir / "dw_irf.stdout.txt", *run_dir.glob("dw_irf_alignout_calls_D*.tsv")]:
        if path.exists():
            path.unlink()
            deleted_any = True
    return deleted_any


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True, type=Path)
    parser.add_argument("--D", required=True, type=int)
    parser.add_argument("--W", required=True, type=int)
    parser.add_argument("--interval-size", required=True, type=int)
    parser.add_argument("--chrom", default="chrY")
    parser.add_argument("--delete-bulky", action="store_true")
    args = parser.parse_args()

    stdout = args.run_dir / "dw_irf.stdout.txt"
    out = args.run_dir / "parsed_calls.tsv"
    if stdout.exists():
        count = parse_stdout(stdout, out, args.D, args.W, args.interval_size, args.chrom)
    else:
        # A missing stdout is acceptable only when a previous compact parse exists.
        if out.exists() and (args.run_dir / "parsed_call_count.txt").exists():
            count = int((args.run_dir / "parsed_call_count.txt").read_text().strip() or "0")
        else:
            out.parent.mkdir(parents=True, exist_ok=True)
            with out.open("w", newline="") as handle:
                csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDS, lineterminator="\n").writeheader()
            count = 0
    bulky_deleted = delete_bulky_files(args.run_dir) if args.delete_bulky else False
    update_metadata(args.run_dir, count, bulky_deleted)
    print(f"compact_parsed\t{args.run_dir}\t{count}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
