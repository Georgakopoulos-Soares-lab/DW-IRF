#!/usr/bin/env python3
"""Convert untouched production chromosomes to contiguous D-value batches."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
from collections import defaultdict
from pathlib import Path

from prepare_nonhuman_primate_global_chunks import partition_d_values


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def task_was_touched(row: dict[str, str]) -> bool:
    task_dir = (
        Path(row["output_base"])
        / "dup_cache_only"
        / row["chrom"]
        / "task_outputs"
        / f"task_{row['task_id']}"
    )
    if not task_dir.exists():
        return False
    return any(task_dir.iterdir())


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--audit-json", required=True, type=Path)
    args = parser.parse_args()

    with args.manifest.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"missing manifest header: {args.manifest}")
        rows = list(reader)
        fields = list(reader.fieldnames)
    if "batch_strategy" not in fields:
        fields.append("batch_strategy")

    backup_manifest = args.manifest.with_name(
        f"{args.manifest.stem}.pre_contiguous{args.manifest.suffix}"
    )
    if not backup_manifest.exists():
        shutil.copy2(args.manifest, backup_manifest)

    groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        groups[(row["species"], row["chrom"])].append(row)

    rewritten: list[dict[str, object]] = []
    preserved: list[dict[str, object]] = []
    for (species, chrom), chrom_rows in groups.items():
        chrom_rows.sort(key=lambda row: int(row["batch_index"]))
        touched = [row for row in chrom_rows if task_was_touched(row)]
        if touched:
            for row in chrom_rows:
                row["batch_strategy"] = "round_robin_legacy"
            preserved.append(
                {
                    "species": species,
                    "chrom": chrom,
                    "tasks": len(chrom_rows),
                    "touched_tasks": len(touched),
                }
            )
            continue

        d_values_path = Path(chrom_rows[0]["d_values_file"])
        d_values = [int(line) for line in d_values_path.read_text().splitlines() if line]
        buckets = partition_d_values(d_values, len(chrom_rows), "contiguous")
        flattened = [value for bucket in buckets for value in bucket]
        if flattened != d_values:
            raise RuntimeError(f"non-contiguous or incomplete rewrite for {species} {chrom}")

        if len(chrom_rows) != len(buckets):
            raise RuntimeError(f"batch-count drift for {species} {chrom}")
        for row, values in zip(chrom_rows, buckets):
            if len(values) != int(row["n_d_values"]):
                raise RuntimeError(
                    f"batch-size drift for {species} {chrom} task {row['task_id']}"
                )
            batch_path = Path(row["batch_file"])
            temporary = batch_path.with_suffix(batch_path.suffix + ".tmp")
            temporary.write_text("".join(f"{value}\n" for value in values))
            temporary.replace(batch_path)
            row["batch_strategy"] = "contiguous"

        rewritten.append(
            {
                "species": species,
                "chrom": chrom,
                "tasks": len(chrom_rows),
                "d_values": len(d_values),
                "first_d": d_values[0],
                "last_d": d_values[-1],
            }
        )

    write_tsv(args.manifest, rows, fields)
    audit = {
        "manifest": str(args.manifest),
        "backup_manifest": str(backup_manifest),
        "strategy": "contiguous",
        "rewritten_chromosomes": rewritten,
        "preserved_legacy_chromosomes": preserved,
        "rewritten_count": len(rewritten),
        "preserved_count": len(preserved),
    }
    args.audit_json.parent.mkdir(parents=True, exist_ok=True)
    args.audit_json.write_text(json.dumps(audit, indent=2) + "\n")

    plan_json = args.manifest.parent / "global_chunk_plan.json"
    if plan_json.exists():
        plan = json.loads(plan_json.read_text())
        plan["batch_strategy"] = "mixed_contiguous_with_preserved_legacy"
        plan["batch_strategy_audit"] = str(args.audit_json)
        plan_json.write_text(json.dumps(plan, indent=2) + "\n")
    print(json.dumps(audit, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
