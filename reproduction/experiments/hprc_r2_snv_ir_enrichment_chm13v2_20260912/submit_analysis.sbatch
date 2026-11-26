#!/bin/bash
#SBATCH -J hprc2_snv_ir
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 08:00:00

set -euo pipefail

ROOT=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_snv_ir_enrichment_chm13v2_20260912
EXP="$ROOT/experiment"

python3 "$EXP/scripts/run_enrichment.py" \
  --sample-index "$EXP/metadata/preprocessed_sample_index.tsv" \
  --input-manifest "$EXP/metadata/input_files.tsv" \
  --raw-dir "$ROOT/raw/hprc" \
  --ir-union-dir "$EXP/metadata/ir_arm_union_bed" \
  --chrom-sizes "$EXP/metadata/chm13v2.chrom.sizes.txt" \
  --experiment-dir "$EXP" \
  --iterations 1000 \
  --seed 20260912
