#!/bin/bash
#SBATCH -J cna_bp_collect
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 02:00:00

set -euo pipefail

EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_cna_breakpoint_ir_enrichment_hg38_20260828}"
SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_cna_breakpoint_ir_enrichment_hg38_20260828/scripts}"
WORK_OUT="${WORK_OUT:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_cna_breakpoint_ir_enrichment_hg38_20260828}"
MAX_PAIRING_ITERATIONS="${MAX_PAIRING_ITERATIONS:-200}"
PAIRING_SOURCE_DIR="${PAIRING_SOURCE_DIR:-}"

mkdir -p "$EXP"/{logs,metadata,results} "$WORK_OUT"/{logs,metadata,results}

collect_args=(--exp-dir "$EXP" --max-pairing-iterations "$MAX_PAIRING_ITERATIONS")
if [ -n "$PAIRING_SOURCE_DIR" ]; then
  collect_args+=(--pairing-source-dir "$PAIRING_SOURCE_DIR")
fi
python3 "$SCRIPT_DIR/collect_breakpoint_ir_enrichment.py" "${collect_args[@]}"
python3 "$SCRIPT_DIR/plot_breakpoint_ir_enrichment.py" \
  --exp-dir "$EXP" \
  --max-pairing-iterations "$MAX_PAIRING_ITERATIONS"

mkdir -p "$WORK_OUT/results/plots"
find "$EXP/results" -maxdepth 1 -type f \( -name '*.tsv' -o -name '*.json' \) \
  -exec rsync -a {} "$WORK_OUT/results/" \;
if [ -d "$EXP/results/plots" ]; then
  rsync -a "$EXP/results/plots/" "$WORK_OUT/results/plots/"
fi
rsync -a "$EXP/metadata/" "$WORK_OUT/metadata/"
rsync -a "$EXP/logs/" "$WORK_OUT/logs/"

echo "[collect] mirrored compact result TSVs/JSONs, plots, metadata, and logs to $WORK_OUT"
echo "[collect] bulky per-chromosome result shards remain on scratch at $EXP/results/by_chrom"
echo "[collect] derived CNV shards remain on scratch at $EXP/cnv_by_chrom"
echo "[collect] pairing-null summaries capped at $MAX_PAIRING_ITERATIONS iterations"
