#!/bin/bash
#SBATCH -J sv_ir_broad
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 12:00:00
#SBATCH --array=0-20%4

set -euo pipefail

EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_sv_ir_enrichment_hg38_20260910}"
SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_sv_ir_enrichment_hg38_20260910/scripts}"
SEED_BASE="${SEED_BASE:-20260910}"
OUT="$EXP/results/raw/broad"
mkdir -p "$OUT"

if [[ "$SLURM_ARRAY_TASK_ID" -eq 0 ]]; then
  "$SCRIPT_DIR/sv_ir_broad" \
    --events "$EXP/derived/events.tsv" \
    --callsets "$EXP/derived/callsets.tsv" \
    --union-dir "$EXP/derived/ir_union" \
    --chrom-sizes "$EXP/metadata/hg38.chrom.sizes.tsv" \
    --out "$OUT/observed.tsv" \
    --file-observed-out "$OUT/file_level_observed.tsv" \
    --seed-base "$SEED_BASE" \
    --observed
else
  START=$(( (SLURM_ARRAY_TASK_ID - 1) * 50 + 1 ))
  END=$(( SLURM_ARRAY_TASK_ID * 50 ))
  "$SCRIPT_DIR/sv_ir_broad" \
    --events "$EXP/derived/events.tsv" \
    --callsets "$EXP/derived/callsets.tsv" \
    --union-dir "$EXP/derived/ir_union" \
    --chrom-sizes "$EXP/metadata/hg38.chrom.sizes.tsv" \
    --out "$OUT/null_${START}_${END}.tsv" \
    --iteration-start "$START" \
    --iteration-end "$END" \
    --seed-base "$SEED_BASE"
fi
