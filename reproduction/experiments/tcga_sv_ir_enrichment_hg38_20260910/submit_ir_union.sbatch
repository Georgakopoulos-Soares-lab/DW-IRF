#!/bin/bash
#SBATCH -J sv_ir_union
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 04:00:00
#SBATCH --array=0-23%6

set -euo pipefail

CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
CHROM="${CHROMS[$SLURM_ARRAY_TASK_ID]}"
EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_sv_ir_enrichment_hg38_20260910}"
SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_sv_ir_enrichment_hg38_20260910/scripts}"
IR_ROOT="${IR_ROOT:-${DWIRF_WORK_ROOT:-$PWD/results}/full_genome_sweep_hg38_p32_20260730}"

mkdir -p "$EXP/derived/ir_union"
"$SCRIPT_DIR/prepare_ir_union" \
  --ir-root "$IR_ROOT" \
  --chrom "$CHROM" \
  --out "$EXP/derived/ir_union/$CHROM.ir_arm_union.tsv"
