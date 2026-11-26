#!/usr/bin/env bash
#SBATCH -J tcga_irrep_collect
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 01:00:00

set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/tcga_ir_repeat_enrichment_20260723"
OUT="${OUT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_ir_repeat_enrichment_20260723}"
WORK_OUT="${WORK_OUT:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_ir_repeat_enrichment_20260723}"

mkdir -p "$EXP/logs" "$WORK_OUT"
cd "$REPO"

python3 "$EXP/tcga_ir_repeat_enrichment.py" collect \
  --out-dir "$OUT" \
  --hs1-sizes "$REPO/data/t2t_hs1/hs1.chrom.sizes.txt" \
  --hg38-sizes "$REPO/data/hg38/hg38.chrom.sizes" \
  --hs1-ir-bed "$REPO/experiments/t2t_ir_arm_enrichment_20260719/results/t2t_chm13_long_ir.ir_arms.merged.bed" \
  --liftover "$REPO/tools/ucsc/liftOver" \
  --bigbedtobed "$REPO/tools/ucsc/bigBedToBed" \
  --hs1-to-hg38-chain "$REPO/data/liftover/hs1ToHg38.over.chain.gz"

rsync -a \
  --exclude='hs1.rmsk.bigBed' \
  --exclude='hs1.rmsk.raw.bed' \
  "$OUT/" "$WORK_OUT/"
