#!/usr/bin/env python3
"""Download public HPRC inputs concurrently, resumably, and with low log volume."""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def load_manifest(path: Path, primary_only: bool) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if primary_only:
        rows = [row for row in rows if row["primary_cohort"] == "yes"]
    destinations = [row["relative_path"] for row in rows]
    if len(destinations) != len(set(destinations)):
        raise SystemExit("Manifest contains duplicate destination paths")
    return rows


def download_one(row: dict[str, str], output_dir: Path) -> dict[str, str | int]:
    destination = output_dir / row["relative_path"]
    destination.parent.mkdir(parents=True, exist_ok=True)
    command = [
        "curl",
        "--location",
        "--fail",
        "--silent",
        "--show-error",
        "--retry",
        "8",
        "--retry-delay",
        "3",
        "--continue-at",
        "-",
        "--output",
        str(destination),
        row["https_url"],
    ]
    completed = subprocess.run(command, text=True, capture_output=True)
    if completed.returncode:
        return {
            **row,
            "status": "failed",
            "bytes": destination.stat().st_size if destination.exists() else 0,
            "message": completed.stderr.strip().replace("\t", " "),
        }
    return {
        **row,
        "status": "downloaded",
        "bytes": destination.stat().st_size,
        "message": "",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--status-tsv", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--all-indexed", action="store_true")
    args = parser.parse_args()

    rows = load_manifest(args.manifest, primary_only=not args.all_indexed)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    print(f"Downloading {len(rows)} files with {args.workers} workers", flush=True)

    completed_count = 0
    lock = threading.Lock()
    results: list[dict[str, str | int]] = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(download_one, row, args.output_dir) for row in rows]
        for future in as_completed(futures):
            result = future.result()
            results.append(result)
            with lock:
                completed_count += 1
                if completed_count % 25 == 0 or result["status"] == "failed":
                    print(
                        f"completed={completed_count}/{len(rows)} status={result['status']}",
                        flush=True,
                    )

    args.status_tsv.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) + ["status", "bytes", "message"]
    with args.status_tsv.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(sorted(results, key=lambda row: (str(row["sample_id"]), str(row["data_type"]))))

    failed = [row for row in results if row["status"] != "downloaded"]
    total_bytes = sum(int(row["bytes"]) for row in results)
    print(f"Downloaded bytes: {total_bytes}", flush=True)
    print(f"Failures: {len(failed)}", flush=True)
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
