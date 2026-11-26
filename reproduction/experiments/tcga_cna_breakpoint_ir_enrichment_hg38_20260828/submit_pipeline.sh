#!/bin/bash
set -euo pipefail

EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_cna_breakpoint_ir_enrichment_hg38_20260828}"
WORK_OUT="${WORK_OUT:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_cna_breakpoint_ir_enrichment_hg38_20260828}"
SCRIPT_DIR="${SCRIPT_DIR:-$WORK_OUT/scripts}"
CNV_DIR="${CNV_DIR:-${DWIRF_DATA_DIR:-$PWD/data}/TCGA_Dataset/TCGA_CNVs}"
IR_ROOT="${IR_ROOT:-${DWIRF_WORK_ROOT:-$PWD/results}/full_genome_sweep_hg38_p32_20260730}"

mkdir -p "$EXP"/{logs,metadata,results,cnv_by_chrom} "$WORK_OUT"/{logs,metadata,results,scripts}

echo "[pipeline] compiling C++ engine"
c++ -std=c++17 -O3 -Wall -Wextra -pedantic \
  "$SCRIPT_DIR/breakpoint_ir_enrichment.cpp" \
  -o "$SCRIPT_DIR/breakpoint_ir_enrichment"

echo "[pipeline] submitting prep, chromosome array, and collector"
prep_job=$(sbatch --parsable \
  --export=ALL,EXP="$EXP",SCRIPT_DIR="$SCRIPT_DIR",CNV_DIR="$CNV_DIR" \
  "$SCRIPT_DIR/submit_prepare_cnv.sbatch")

array_job=$(sbatch --parsable \
  --dependency=afterok:"$prep_job" \
  --export=ALL,EXP="$EXP",SCRIPT_DIR="$SCRIPT_DIR",IR_ROOT="$IR_ROOT",ITERATIONS=1000,PAIRING_ITERATIONS=1000,SEED_BASE=20260828 \
  "$SCRIPT_DIR/submit_breakpoint_array.sbatch")

collect_job=$(sbatch --parsable \
  --dependency=afterok:"$array_job" \
  --export=ALL,EXP="$EXP",SCRIPT_DIR="$SCRIPT_DIR",WORK_OUT="$WORK_OUT" \
  "$SCRIPT_DIR/submit_collect.sbatch")

cat <<EOF
prep_job=$prep_job
array_job=$array_job
collect_job=$collect_job
scratch_exp=$EXP
work_out=$WORK_OUT
cnv_input_read_in_place=$CNV_DIR
ir_root=$IR_ROOT
EOF
