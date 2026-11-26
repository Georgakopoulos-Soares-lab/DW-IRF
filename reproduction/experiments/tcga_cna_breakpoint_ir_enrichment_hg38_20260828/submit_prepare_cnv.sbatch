#!/bin/bash
#SBATCH -J prep_cna_bp
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 04:00:00

set -euo pipefail

EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_cna_breakpoint_ir_enrichment_hg38_20260828}"
SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_cna_breakpoint_ir_enrichment_hg38_20260828/scripts}"
CNV_DIR="${CNV_DIR:-${DWIRF_DATA_DIR:-$PWD/data}/TCGA_Dataset/TCGA_CNVs}"

mkdir -p "$EXP"/{cnv_by_chrom,logs,metadata,results}

echo "[prepare] EXP=$EXP"
echo "[prepare] CNV_DIR=$CNV_DIR"
echo "[prepare] SCRIPT_DIR=$SCRIPT_DIR"
echo "[prepare] raw CNV files are read in place; they are not moved or copied"

python3 "$SCRIPT_DIR/prepare_cnv_by_chrom.py" \
  --cnv-dir "$CNV_DIR" \
  --out-dir "$EXP"
