#!/usr/bin/env bash
set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/tcga_ir_repeat_enrichment_20260723"
OUT="${OUT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_ir_repeat_enrichment_hg38_native_20261005}"
HG38_IR_ARCHIVE="${HG38_IR_ARCHIVE:-${DWIRF_WORK_ROOT:-$PWD/results}/hg38_ir_tables_and_fai_20260828.tar.gz}"

mkdir -p "$OUT"
cd "$REPO"

python3 "$EXP/tcga_ir_repeat_enrichment.py" prepare \
  --out-dir "$OUT" \
  --hs1-sizes "$REPO/data/t2t_hs1/hs1.chrom.sizes.txt" \
  --hg38-sizes "$REPO/data/hg38/hg38.chrom.sizes" \
  --hs1-ir-bed "$REPO/experiments/t2t_ir_arm_enrichment_20260719/results/t2t_chm13_long_ir.ir_arms.merged.bed" \
  --hg38-ir-archive "$HG38_IR_ARCHIVE" \
  --skip-repeat-analysis \
  --n-permutations 1000
