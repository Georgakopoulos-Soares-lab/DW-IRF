#!/usr/bin/env python3
"""Run IR substrate composition shards for all nuclear chromosomes."""

from __future__ import annotations

import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
EXP = Path(__file__).resolve().parents[1]
REPO = EXP.parents[1]


def run_chrom(chrom: str, force: bool) -> tuple[str, int]:
    out_dir = EXP / "results/by_chrom"
    out = out_dir / f"{chrom}.ir_substrate_summary.tsv.gz"
    if out.exists() and out.stat().st_size > 0 and not force:
        return chrom, 0
    cmd = [
        "python3",
        str(EXP / "scripts/compute_ir_substrate_chrom.py"),
        "--chrom",
        chrom,
        "--ir-tsv",
        str(REPO / f"experiments/t2t_full_genome_sweep/data/{chrom}/tables/all_arm1000_contained_filtered_compact.tsv"),
        "--rmsk-bed",
        str(EXP / f"annotations/repeatmasker_by_chrom/{chrom}.rmsk.simple.bed"),
        "--censat-bed",
        str(REPO / "data/t2t_hs1/annotations/chm13v2.0_censat_v2.0.bed"),
        "--sedef-blocks-bed",
        str(EXP / f"annotations/sedef_by_chrom/{chrom}.sedef.blocks.bed"),
        "--sedef-pairs-tsv",
        str(EXP / f"annotations/sedef_by_chrom/{chrom}.sedef.pairs.tsv"),
        "--gene-body-bed",
        str(REPO / "experiments/t2t_ir_arm_enrichment_20260719/results/derived_annotations/gene_body.bed"),
        "--centromeres-tsv",
        str(REPO / "experiments/t2t_ir_arm_enrichment_20260719/results/t2t_chm13_long_ir.binned_ir_arm_coverage.centromeres.centromere_positions.tsv"),
        "--out-dir",
        str(out_dir),
    ]
    log = EXP / "logs" / f"{chrom}.compute.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("w") as handle:
        proc = subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT)
    return chrom, proc.returncode


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chroms", nargs="*", default=CHROMS)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    failed = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_chrom, chrom, args.force): chrom for chrom in args.chroms}
        for future in as_completed(futures):
            chrom, code = future.result()
            print(f"[run_all] {chrom} exit={code}", flush=True)
            if code != 0:
                failed.append(chrom)
    if failed:
        print("[run_all] failed: " + ",".join(failed), flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
