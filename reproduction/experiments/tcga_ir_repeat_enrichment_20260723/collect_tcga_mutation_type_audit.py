#!/usr/bin/env python3
"""Collect sharded TCGA mutation-type audit JSON files."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


def add_counts(target: Counter, source: dict[str, int]) -> None:
    for key, value in source.items():
        target[key] += int(value)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--shard-dir", required=True, type=Path)
    parser.add_argument("--out-json", required=True, type=Path)
    parser.add_argument("--out-type-tsv", required=True, type=Path)
    parser.add_argument("--out-length-tsv", required=True, type=Path)
    parser.add_argument("--top-longest", type=int, default=50)
    args = parser.parse_args()

    paths = sorted(args.shard_dir.glob("shard_*.mutation_type_audit.json"))
    if not paths:
        raise FileNotFoundError(f"No shard audit JSON files found in {args.shard_dir}")

    event_type_counts = Counter()
    event_type_ir_counts = Counter()
    span_bp_counts = Counter()
    ref_len_counts = Counter()
    alt_len_counts = Counter()
    ir_overlap_counts = Counter()
    top_longest = []
    total_events = 0
    bad_rows = 0
    files = 0

    for path in paths:
        data = json.loads(path.read_text())
        total_events += int(data["total_events"])
        bad_rows += int(data["bad_rows"])
        files += int(data["files"])
        add_counts(event_type_counts, data.get("event_type_counts", {}))
        add_counts(event_type_ir_counts, data.get("event_type_counts_any_ir_overlap", {}))
        add_counts(span_bp_counts, data.get("span_bp_counts", {}))
        add_counts(ref_len_counts, data.get("ref_len_counts", {}))
        add_counts(alt_len_counts, data.get("alt_len_max_counts", {}))
        add_counts(ir_overlap_counts, data.get("ir_overlap_counts", {}))
        top_longest.extend(data.get("top_longest", []))

    top_longest.sort(
        key=lambda x: (int(x["span_bp"]), int(x["ref_len"]), int(x["alt_len_max"])),
        reverse=True,
    )
    top_longest = top_longest[: args.top_longest]
    max_span = max((int(k) for k in span_bp_counts), default=0)

    summary = {
        "shard_files": len(paths),
        "files": files,
        "total_events": total_events,
        "bad_rows": bad_rows,
        "max_span_bp": max_span,
        "event_type_counts": dict(event_type_counts),
        "event_type_fractions": {k: v / total_events for k, v in event_type_counts.items()},
        "ir_overlap_counts": dict(ir_overlap_counts),
        "event_type_counts_any_ir_overlap": dict(event_type_ir_counts),
        "span_bp_counts": dict(span_bp_counts),
        "ref_len_counts": dict(ref_len_counts),
        "alt_len_max_counts": dict(alt_len_counts),
        "top_longest": top_longest,
    }

    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(summary, indent=2) + "\n")

    with args.out_type_tsv.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["event_type", "events", "fraction", "events_with_any_ir_overlap"])
        for event_type, count in event_type_counts.most_common():
            writer.writerow([event_type, count, count / total_events, event_type_ir_counts.get(event_type, 0)])

    with args.out_length_tsv.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["span_bp", "events"])
        for span_s, count in sorted(span_bp_counts.items(), key=lambda item: int(item[0])):
            writer.writerow([span_s, count])


if __name__ == "__main__":
    main()
