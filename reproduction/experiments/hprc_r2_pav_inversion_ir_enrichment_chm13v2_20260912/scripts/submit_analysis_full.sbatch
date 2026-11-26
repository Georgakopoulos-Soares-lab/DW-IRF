#!/bin/bash
#SBATCH -J hprc_pav_inv_ir
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 02:00:00

set -euo pipefail

ROOT=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912
EXP="$ROOT/experiment"
WORK=${DWIRF_WORK_ROOT:-$PWD/results}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912

mkdir -p "$EXP/scripts" "$EXP/metadata" "$EXP/results" "$EXP/null"
rsync -a "$WORK/scripts/" "$EXP/scripts/"
rsync -a "$WORK/metadata/" "$EXP/metadata/"

python3 "$EXP/scripts/run_pav_inversion_enrichment.py" \
    --events "$WORK/compact/cohort_inversions.primary.tsv" \
    --samples "$WORK/metadata/samples_used.tsv" \
    --callable-dir "$WORK/metadata/callable_bed" \
    --ir-manifest "$WORK/metadata/ir_catalog_manifest.tsv" \
    --chrom-sizes "$WORK/metadata/chm13v2.chrom.sizes.txt" \
    --experiment-dir "$EXP" \
    --iterations 1000 \
    --seed 20260912

test -s "$EXP/results/inversion_genomewide_enrichment.tsv"
test -s "$EXP/results/inversion_size_stratified_enrichment.tsv"
test -s "$EXP/results/inversion_ir_mapping.tsv"
test -s "$EXP/null/circular_shift_null_iterations.tsv.gz"
test "$(awk -F '\t' 'NR>1 && $2 != "PASS" {n++} END {print n+0}' "$EXP/metadata/validation_report.txt")" -eq 0

(
    cd "$EXP"
    find scripts metadata results null -type f \
        ! -name final_artifact_checksums.sha256 -print0 \
        | sort -z \
        | xargs -0 sha256sum > metadata/final_artifact_checksums.sha256
)

mkdir -p "$WORK"
rsync -a "$EXP/scripts/" "$WORK/scripts/"
rsync -a "$EXP/metadata/" "$WORK/metadata/"
rsync -a "$EXP/results/" "$WORK/results/"
rsync -a "$EXP/null/" "$WORK/null/"

du -sh "$EXP/results" "$EXP/null" "$EXP/metadata" "$WORK"
