#!/usr/bin/env python3
"""Validate a DW-IRF TACC test/calibration/full sweep output directory."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

from contained_filter_ir_calls import read_calls, call_contained_in

csv.field_size_limit(sys.maxsize)


def read_ds(path: Path) -> list[int]:
    return [int(line.strip()) for line in path.read_text().splitlines() if line.strip() and not line.startswith("#")]


def load_meta(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except Exception:
        return {}


def fail(errors: list[str], msg: str) -> None:
    errors.append(msg)


def check_no_contained(final_path: Path, tol: int, errors: list[str]) -> None:
    if not final_path.exists():
        fail(errors, f"missing final contained-filter output: {final_path}")
        return
    _, calls = read_calls(final_path)
    for i, a in enumerate(calls):
        for j, b in enumerate(calls):
            if i == j:
                continue
            if call_contained_in(a, b, tol):
                fail(errors, f"contained call remains: {a.call_id} inside {b.call_id}")
                return


def check_no_union_columns(final_path: Path, errors: list[str]) -> None:
    if not final_path.exists():
        return
    with final_path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
    forbidden = [h for h in header if any(term in h.lower() for term in ("union", "merged_locus", "cluster_left", "cluster_right"))]
    if forbidden:
        fail(errors, f"final output contains forbidden cluster/union columns: {forbidden}")


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--requested-d-values", required=True, type=Path)
    p.add_argument("--runs-root", required=True, type=Path)
    p.add_argument("--results-dir", required=True, type=Path)
    p.add_argument("--w", type=int, default=1200)
    p.add_argument("--min-arm-len", type=int, default=1000)
    p.add_argument("--containment-tolerance-bp", type=int, default=0)
    args = p.parse_args()

    errors: list[str] = []
    warnings: list[str] = []
    for d in read_ds(args.requested_d_values):
        rd = args.runs_root / f"D{d}_W{args.w}"
        if not rd.exists():
            fail(errors, f"missing run directory for D={d}: {rd}")
            continue
        for name in ("dw_irf.stderr.txt", "run_metadata.json"):
            if not (rd / name).exists():
                fail(errors, f"missing {name} for D={d}")
        if not (rd / "dw_irf.stdout.txt").exists():
            mode = rd / "compact_parse_mode.txt"
            if not mode.exists() or "coordinate_only_no_sequences" not in mode.read_text(errors="replace"):
                fail(errors, f"missing dw_irf.stdout.txt for D={d} without compact parse marker")
        meta = load_meta(rd / "run_metadata.json")
        exit_code = meta.get("exit_code", meta.get("returncode"))
        if exit_code != 0:
            fail(errors, f"D={d} exit_code is {exit_code}")
        parsed = rd / "parsed_calls.tsv"
        if not parsed.exists():
            fail(errors, f"missing parsed_calls.tsv for D={d}")
        else:
            with parsed.open(newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                if reader.fieldnames is None:
                    fail(errors, f"parsed_calls.tsv has no header for D={d}")
                forbidden = {"raw_line", "raw_source_file", "sequence", "left_sequence", "right_sequence", "ir_sequence"}
                bad = forbidden.intersection({h.lower() for h in (reader.fieldnames or [])})
                if bad:
                    fail(errors, f"D={d} parsed_calls.tsv contains forbidden sequence/raw columns: {sorted(bad)}")
        if (rd / "parsed_call_count.txt").exists() and (rd / "parsed_calls.tsv").exists():
            count = int((rd / "parsed_call_count.txt").read_text().strip() or "0")
            if count == 0:
                warnings.append(f"D={d} explicitly had no parsed calls")

    final_path = args.results_dir / "tables" / f"all_arm{args.min_arm_len}_contained_filtered_compact.tsv"
    if not final_path.exists():
        final_path = args.results_dir / "tables" / "all_arm1k_contained_filtered.tsv"
    if final_path.exists():
        with final_path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                try:
                    if int(float(row.get("min_arm_len", 0))) < args.min_arm_len:
                        fail(errors, f"final call below min arm: {row.get('raw_call_id')}")
                        break
                except ValueError:
                    fail(errors, "final output contains invalid min_arm_len")
                    break
    check_no_contained(final_path, args.containment_tolerance_bp, errors)
    check_no_union_columns(final_path, errors)

    report = args.results_dir / "validation_report.tsv"
    report.parent.mkdir(parents=True, exist_ok=True)
    with report.open("w") as out:
        out.write("level\tmessage\n")
        for msg in warnings:
            out.write(f"warning\t{msg}\n")
        for msg in errors:
            out.write(f"error\t{msg}\n")
        if not errors:
            out.write("ok\tvalidation passed\n")
    print(f"validation_report\t{report}")
    if errors:
        print(f"failed_checks\t{len(errors)}")
        for msg in errors[:20]:
            print(f"ERROR\t{msg}")
        return 1
    print("validation_status\tpassed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
