#!/bin/bash
#SBATCH -J hprc_pav_inv_pilot
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 00:30:00

set -euo pipefail

ROOT=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912
EXP="$ROOT/experiment"
WORK=${DWIRF_WORK_ROOT:-$PWD/results}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912
PILOT="$ROOT/pilot_analysis_chr22_i20"

python3 "$EXP/scripts/run_pav_inversion_enrichment.py" \
    --events "$ROOT/compact/cohort_inversions.primary.tsv" \
    --samples "$EXP/metadata/samples_used.tsv" \
    --callable-dir "$WORK/metadata/callable_bed" \
    --ir-manifest "$EXP/metadata/ir_catalog_manifest.tsv" \
    --chrom-sizes "$EXP/metadata/chm13v2.chrom.sizes.txt" \
    --experiment-dir "$PILOT" \
    --iterations 20 \
    --seed 20260912 \
    --chrom chr22 \
    --pilot

du -sh "$PILOT"
