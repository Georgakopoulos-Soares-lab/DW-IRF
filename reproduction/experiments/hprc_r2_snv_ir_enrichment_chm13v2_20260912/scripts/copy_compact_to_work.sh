#!/bin/bash
set -euo pipefail

SCRATCH_EXP=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_snv_ir_enrichment_chm13v2_20260912/experiment
WORK_EXP=${DWIRF_WORK_ROOT:-$PWD/results}/hprc_r2_snv_ir_enrichment_chm13v2_20260912

mkdir -p "$WORK_EXP"
rsync -a \
  --exclude intermediate \
  --exclude __pycache__ \
  "$SCRATCH_EXP/" "$WORK_EXP/"

du -sh "$SCRATCH_EXP/results" "$SCRATCH_EXP/null" "$SCRATCH_EXP/metadata" "$WORK_EXP"
