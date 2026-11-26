#!/bin/bash
#SBATCH -J cna_bp_ir
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 24:00:00
#SBATCH --array=0-23%6

set -euo pipefail

CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
CHROM="${CHROMS[$SLURM_ARRAY_TASK_ID]}"

EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_cna_breakpoint_ir_enrichment_hg38_20260828}"
SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_cna_breakpoint_ir_enrichment_hg38_20260828/scripts}"
IR_ROOT="${IR_ROOT:-${DWIRF_WORK_ROOT:-$PWD/results}/full_genome_sweep_hg38_p32_20260730}"
CNV_SHARD_DIR="${CNV_SHARD_DIR:-$EXP/cnv_by_chrom}"
ITERATIONS="${ITERATIONS:-1000}"
PAIRING_ITERATIONS="${PAIRING_ITERATIONS:-1000}"
SEED_BASE="${SEED_BASE:-20260828}"

mkdir -p "$EXP"/{logs,metadata,results/by_chrom}

echo "[breakpoint] CHROM=$CHROM"
echo "[breakpoint] EXP=$EXP"
echo "[breakpoint] CNV_SHARD_DIR=$CNV_SHARD_DIR"
echo "[breakpoint] IR_ROOT=$IR_ROOT"
echo "[breakpoint] ITERATIONS=$ITERATIONS PAIRING_ITERATIONS=$PAIRING_ITERATIONS"

"$SCRIPT_DIR/breakpoint_ir_enrichment" \
  --out-dir "$EXP" \
  --cnv-dir "$CNV_SHARD_DIR" \
  --ir-root "$IR_ROOT" \
  --chrom-dir "$IR_ROOT/chromosomes" \
  --chrom "$CHROM" \
  --iterations "$ITERATIONS" \
  --pairing-iterations "$PAIRING_ITERATIONS" \
  --seed-base "$SEED_BASE"
