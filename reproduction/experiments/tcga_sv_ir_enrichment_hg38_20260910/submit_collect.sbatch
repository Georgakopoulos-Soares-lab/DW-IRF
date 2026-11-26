#!/bin/bash
#SBATCH -J sv_ir_collect
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 04:00:00

set -euo pipefail

EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_sv_ir_enrichment_hg38_20260910}"
SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_sv_ir_enrichment_hg38_20260910/scripts}"
WORK_OUT="${WORK_OUT:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_sv_ir_enrichment_hg38_20260910}"
COMPACT="$EXP/compact"

rm -rf "$COMPACT"
mkdir -p "$COMPACT" "$WORK_OUT/results" "$WORK_OUT/metadata" "$WORK_OUT/logs"
python3 "$SCRIPT_DIR/collect_sv_ir_enrichment.py" \
  --exp-dir "$EXP" \
  --out-dir "$COMPACT" \
  --pairing-iterations 0
rsync -a --delete "$COMPACT/results/" "$WORK_OUT/results/"
rsync -a --delete "$COMPACT/metadata/" "$WORK_OUT/metadata/"
rsync -a "$EXP/logs/" "$WORK_OUT/logs/"

du -sh "$COMPACT" "$EXP/results/raw" "$WORK_OUT"
