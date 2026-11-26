#!/usr/bin/env python3
"""Summarize a large DW-IRF catalogue without retaining expanded local data.

The catalogue is streamed once into per-chromosome arm intervals on node-local
storage. Each chromosome is then sorted, merged, summarized, and deleted. This
keeps shared-filesystem use and inode counts small even for tens of millions of
calls.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path


REQUIRED_COLUMNS = (
    "chrom",
    "left_start",
    "left_end",
    "right_start",
    "right_end",
    "min_arm_len",
    "mean_arm_len",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--species", required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--catalogue", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--expected-count", type=int, required=True)
    parser.add_argument("--sort-threads", type=int, default=8)
    parser.add_argument("--expected-sha256")
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_metadata(path: Path, species: str) -> tuple[str, list[dict[str, object]]]:
    rows: list[dict[str, object]] = []
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["species"] == species:
                rows.append(
                    {
                        "chromosome": row["chromosome"],
                        "chromosome_length": int(row["chromosome_length"]),
                    }
                )
                assembly = row["assembly_version"]
    if not rows:
        raise ValueError(f"No metadata rows found for {species}")
    assemblies = {
        row["assembly_version"]
        for row in csv.DictReader(path.open(), delimiter="\t")
        if row["species"] == species
    }
    if len(assemblies) != 1:
        raise ValueError(f"Expected one assembly for {species}, found {assemblies}")
    return next(iter(assemblies)), rows


def catalogue_reader(path: Path) -> list[str]:
    return ["zstdcat", str(path)] if path.suffix == ".zst" else ["cat", str(path)]


def extract_intervals(
    catalogue: Path, temp_dir: Path
) -> tuple[dict[str, int], dict[int, int], dict[str, int]]:
    counts_path = temp_dir / "counts.tsv"
    histogram_path = temp_dir / "mean_arm_twice.hist.tsv"
    qc_path = temp_dir / "stream_qc.tsv"
    awk_program = r'''
BEGIN { FS=OFS="\t" }
NR == 1 {
  for (i=1; i<=NF; i++) col[$i]=i
  required="chrom left_start left_end right_start right_end min_arm_len mean_arm_len"
  n=split(required, req, " ")
  for (i=1; i<=n; i++) if (!(req[i] in col)) {
    print "missing required column: " req[i] > "/dev/stderr"; exit 2
  }
  next
}
{
  chrom=$(col["chrom"])
  left_start=int($(col["left_start"]))-1
  left_end=int($(col["left_end"]))
  right_start=int($(col["right_start"]))-1
  right_end=int($(col["right_end"]))
  min_arm=int($(col["min_arm_len"]))
  mean_twice=int($(col["mean_arm_len"])*2+0.5)
  path=outdir "/" chrom ".arms.tsv"
  print left_start, left_end > path
  print right_start, right_end > path
  counts[chrom]++
  hist[mean_twice]++
  total++
  if (total == 1 || min_arm < observed_min_arm) observed_min_arm=min_arm
  if (left_start < 0 || right_start < 0 || left_end <= left_start || right_end <= right_start) bad_coords++
}
END {
  for (chrom in counts) print chrom, counts[chrom] > counts_path
  for (value in hist) print value, hist[value] > histogram_path
  print "total_rows", total+0 > qc_path
  print "minimum_min_arm_bp", observed_min_arm+0 > qc_path
  print "invalid_coordinate_rows", bad_coords+0 > qc_path
}
'''
    env = os.environ.copy()
    env.update(
        {
            "outdir": str(temp_dir),
            "counts_path": str(counts_path),
            "histogram_path": str(histogram_path),
            "qc_path": str(qc_path),
        }
    )
    reader = subprocess.Popen(catalogue_reader(catalogue), stdout=subprocess.PIPE)
    assert reader.stdout is not None
    awk = subprocess.run(
        [
            "awk",
            f"-voutdir={temp_dir}",
            f"-vcounts_path={counts_path}",
            f"-vhistogram_path={histogram_path}",
            f"-vqc_path={qc_path}",
            awk_program,
        ],
        stdin=reader.stdout,
        env=env,
        check=False,
    )
    reader.stdout.close()
    reader_status = reader.wait()
    if reader_status or awk.returncode:
        raise RuntimeError(
            f"Catalogue extraction failed: reader={reader_status}, awk={awk.returncode}"
        )

    counts = {}
    with counts_path.open() as handle:
        for chrom, count in csv.reader(handle, delimiter="\t"):
            counts[chrom] = int(count)
    histogram = {}
    with histogram_path.open() as handle:
        for value, count in csv.reader(handle, delimiter="\t"):
            histogram[int(value)] = int(count)
    qc = {}
    with qc_path.open() as handle:
        for key, value in csv.reader(handle, delimiter="\t"):
            qc[key] = int(value)
    return counts, histogram, qc


def merge_chromosome(path: Path, chrom_length: int, threads: int) -> tuple[int, int]:
    merge_program = r'''
BEGIN { FS=OFS="\t" }
NR == 1 { start=$1; end=$2; if (start < 0 || end > chrom_length) out_of_bounds++; next }
{
  if ($1 < 0 || $2 > chrom_length) out_of_bounds++
  if ($1 <= end) { if ($2 > end) end=$2 }
  else { union_bp += end-start; intervals++; start=$1; end=$2 }
}
END {
  if (NR > 0) { union_bp += end-start; intervals++ }
  print union_bp+0, intervals+0, out_of_bounds+0
}
'''
    sorter = subprocess.Popen(
        [
            "sort",
            f"--parallel={threads}",
            "-S",
            "65%",
            "-k1,1n",
            "-k2,2n",
            str(path),
        ],
        stdout=subprocess.PIPE,
        env={**os.environ, "LC_ALL": "C"},
        text=True,
    )
    assert sorter.stdout is not None
    merged = subprocess.run(
        ["awk", f"-vchrom_length={chrom_length}", merge_program],
        stdin=sorter.stdout,
        capture_output=True,
        text=True,
        check=False,
    )
    sorter.stdout.close()
    sort_status = sorter.wait()
    if sort_status or merged.returncode:
        raise RuntimeError(
            f"Interval merge failed for {path.name}: sort={sort_status}, awk={merged.returncode}"
        )
    union_bp, interval_count, out_of_bounds = map(int, merged.stdout.split())
    if out_of_bounds:
        raise ValueError(f"{path.name}: {out_of_bounds} arm intervals outside chromosome bounds")
    return union_bp, interval_count


def exact_median_from_histogram(histogram: dict[int, int]) -> float:
    total = sum(histogram.values())
    if not total:
        return float("nan")
    targets = {(total - 1) // 2, total // 2}
    seen = 0
    values: list[int] = []
    for value, count in sorted(histogram.items()):
        while targets and min(targets) < seen + count:
            target = min(targets)
            values.append(value)
            targets.remove(target)
        seen += count
        if not targets:
            break
    return (sum(values) / len(values)) / 2.0


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    assembly, metadata = read_metadata(args.metadata, args.species)
    expected_chroms = {str(row["chromosome"]) for row in metadata}

    if args.catalogue.suffix == ".zst":
        subprocess.run(["zstd", "-tq", str(args.catalogue)], check=True)
    observed_sha256 = sha256(args.catalogue)
    if args.expected_sha256 and observed_sha256 != args.expected_sha256:
        raise ValueError("Catalogue SHA-256 does not match the compact summary")

    temp_root = Path(os.environ.get("SLURM_TMPDIR", tempfile.gettempdir()))
    temp_dir = Path(tempfile.mkdtemp(prefix=f"dwirf_{args.species}_", dir=temp_root))
    try:
        counts, histogram, stream_qc = extract_intervals(args.catalogue, temp_dir)
        observed_chroms = set(counts)
        if observed_chroms != expected_chroms:
            raise ValueError(
                f"Chromosome mismatch: missing={sorted(expected_chroms-observed_chroms)}, "
                f"extra={sorted(observed_chroms-expected_chroms)}"
            )
        if stream_qc["total_rows"] != args.expected_count:
            raise ValueError(
                f"Row-count mismatch: {stream_qc['total_rows']} != {args.expected_count}"
            )
        if stream_qc["minimum_min_arm_bp"] < 1000:
            raise ValueError("Catalogue contains a retained arm shorter than 1 kb")
        if stream_qc["invalid_coordinate_rows"]:
            raise ValueError("Catalogue contains invalid arm coordinates")

        chromosome_rows: list[dict[str, object]] = []
        for row in metadata:
            chrom = str(row["chromosome"])
            chrom_length = int(row["chromosome_length"])
            interval_path = temp_dir / f"{chrom}.arms.tsv"
            union_bp, union_intervals = merge_chromosome(
                interval_path, chrom_length, args.sort_threads
            )
            interval_path.unlink()
            chromosome_rows.append(
                {
                    "species": args.species,
                    "assembly": assembly,
                    "chromosome": chrom,
                    "chromosome_length_bp": chrom_length,
                    "N_IRs": counts[chrom],
                    "arm_union_bp": union_bp,
                    "arm_coverage_fraction": union_bp / chrom_length,
                    "arm_coverage_percent": 100 * union_bp / chrom_length,
                    "arm_union_intervals": union_intervals,
                }
            )

        genome_bp = sum(int(row["chromosome_length_bp"]) for row in chromosome_rows)
        total_calls = sum(int(row["N_IRs"]) for row in chromosome_rows)
        arm_union_bp = sum(int(row["arm_union_bp"]) for row in chromosome_rows)
        genome_row = {
            "species": args.species,
            "assembly": assembly,
            "genome_bp": genome_bp,
            "N_IRs": total_calls,
            "IRs_per_Gb": total_calls / (genome_bp / 1e9),
            "arm_union_bp": arm_union_bp,
            "arm_coverage_fraction": arm_union_bp / genome_bp,
            "arm_coverage_percent": 100 * arm_union_bp / genome_bp,
            "median_arm_bp": exact_median_from_histogram(histogram),
        }

        chromosome_path = args.outdir / f"{args.species}.chromosome_arm_coverage.tsv"
        genome_path = args.outdir / f"{args.species}.genome_summary.tsv"
        validation_path = args.outdir / f"{args.species}.validation.json"
        write_tsv(chromosome_path, list(chromosome_rows[0]), chromosome_rows)
        write_tsv(genome_path, list(genome_row), [genome_row])
        validation = {
            "species": args.species,
            "assembly": assembly,
            "catalogue": str(args.catalogue),
            "catalogue_bytes": args.catalogue.stat().st_size,
            "catalogue_sha256": observed_sha256,
            "archive_integrity_checked": args.catalogue.suffix == ".zst",
            "expected_calls": args.expected_count,
            "observed_calls": total_calls,
            "chromosomes": len(chromosome_rows),
            "genome_bp": genome_bp,
            "minimum_retained_arm_bp": stream_qc["minimum_min_arm_bp"],
            "invalid_coordinate_rows": stream_qc["invalid_coordinate_rows"],
            "arm_union_excludes_spacers": True,
            "overlapping_arm_bases_counted_once": True,
        }
        validation_path.write_text(json.dumps(validation, indent=2) + "\n")
        print(json.dumps(genome_row, sort_keys=True))
    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
