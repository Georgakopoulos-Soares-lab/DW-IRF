#!/bin/bash
#SBATCH -J hprc2_snv_prep
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH -t 04:00:00

set -euo pipefail

ROOT=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_snv_ir_enrichment_chm13v2_20260912
EXP="$ROOT/experiment"

mkdir -p "$EXP/logs" "$ROOT/derived/snv_binary"

python3 "$EXP/scripts/preprocess_callsets.py" \
  --manifest "$EXP/metadata/input_files.tsv" \
  --raw-dir "$ROOT/raw/hprc" \
  --output-dir "$ROOT/derived/snv_binary" \
  --metadata-dir "$EXP/metadata" \
  --chrom-sizes "$EXP/metadata/chm13v2.chrom.sizes.txt" \
  --workers "${SLURM_CPUS_PER_TASK}"
