#!/bin/bash
#SBATCH -J hprc_inv_broad
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 00:30:00
set -euo pipefail
EXP=${DWIRF_REPO_ROOT:-$PWD}/experiments/hprc_r2_pav_inversion_ir_broad_20261010
python3 "$EXP/scripts/run_broad_enrichment.py" \
    --events "$EXP/compact/cohort_inversions.pass.tsv" \
    --samples "$EXP/metadata/samples_used.tsv" \
    --ir-manifest "$EXP/metadata/ir_catalog_manifest.tsv" \
    --chrom-sizes "$EXP/metadata/chm13v2.chrom.sizes.txt" \
    --experiment-dir "$EXP" --null-domain whole-autosome \
    --iterations 1000 --seed 20260912
test -s "$EXP/results/inversion_ir_mapping.tsv"
test "$(awk -F '\t' 'NR>1 && $2 != "PASS" {n++} END {print n+0}' "$EXP/metadata/validation_report.txt")" -eq 0
