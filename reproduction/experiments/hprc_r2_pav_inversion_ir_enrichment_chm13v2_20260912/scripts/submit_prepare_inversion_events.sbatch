#!/bin/bash
#SBATCH -J hprc_pav_inv_prep
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 00:30:00

set -euo pipefail

ROOT=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912
EXP="$ROOT/experiment"
WORK=${DWIRF_WORK_ROOT:-$PWD/results}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912
SNV_RAW=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_snv_ir_enrichment_chm13v2_20260912/raw/hprc

python3 "$EXP/scripts/prepare_inversion_events.py" \
    --manifest "$EXP/metadata/inputs.tsv" \
    --compact-dir "$ROOT/compact/per_sample" \
    --existing-callable-root "$SNV_RAW" \
    --callable-output-dir "$EXP/metadata/callable_bed" \
    --chrom-sizes "$EXP/metadata/chm13v2.chrom.sizes.txt" \
    --events-output "$ROOT/compact/cohort_inversions.primary.tsv" \
    --metadata-dir "$EXP/metadata"

test "$(find "$EXP/metadata/callable_bed" -type f -name '*.bed' | wc -l)" -eq 231
test -s "$ROOT/compact/cohort_inversions.primary.tsv"

mkdir -p "$WORK"
rsync -a "$EXP/scripts/" "$WORK/scripts/"
rsync -a "$EXP/metadata/" "$WORK/metadata/"
rsync -a "$ROOT/compact/" "$WORK/compact/"

du -sh "$ROOT/compact" "$EXP/metadata" "$WORK"
