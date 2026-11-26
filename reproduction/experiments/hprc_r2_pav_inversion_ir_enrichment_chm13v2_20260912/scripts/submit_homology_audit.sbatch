#!/bin/bash
#SBATCH -J pav_inv_hom_audit
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 00:30:00

set -euo pipefail

SCRATCH_ROOT=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912
AUDIT="$SCRATCH_ROOT/homology_audit_recompute"
WORK=${DWIRF_WORK_ROOT:-$PWD/results}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912

mkdir -p "$AUDIT/compact" "$AUDIT/results" "$AUDIT/null" "$AUDIT/metadata"
cp "$WORK/compact/cohort_inversions.primary.tsv" "$AUDIT/compact/"

python3 "$WORK/scripts/run_pav_inversion_enrichment.py" \
    --events "$WORK/compact/cohort_inversions.primary.tsv" \
    --samples "$WORK/metadata/samples_used.tsv" \
    --callable-dir "$WORK/metadata/callable_bed" \
    --ir-manifest "$WORK/metadata/ir_catalog_manifest.tsv" \
    --chrom-sizes "$WORK/metadata/chm13v2.chrom.sizes.txt" \
    --experiment-dir "$AUDIT" \
    --iterations 1000 \
    --seed 20260912

for name in \
    inversion_genomewide_enrichment.tsv \
    inversion_size_stratified_enrichment.tsv \
    paired_arm_enrichment.tsv \
    homologous_offset_enrichment.tsv \
    chromosome_inversion_enrichment.tsv \
    per_sample_inversion_statistics.tsv \
    inversion_ir_mapping.tsv
do
    diff -q "$WORK/results/$name" "$AUDIT/results/$name"
done
diff -q "$WORK/null/circular_shift_null_summary.tsv" "$AUDIT/null/circular_shift_null_summary.tsv"
diff -u \
    <(gzip -cd "$WORK/null/circular_shift_null_iterations.tsv.gz") \
    <(gzip -cd "$AUDIT/null/circular_shift_null_iterations.tsv.gz")

python3 "$WORK/scripts/audit_homology_null.py" --experiment-dir "$AUDIT"
cp "$AUDIT/null/same_ir_null_event_matches.tsv.gz" "$WORK/null/"
cp "$AUDIT/results/homology_null_interval_audit.tsv" "$WORK/results/"
cp "$AUDIT/metadata/validation_report.txt" "$WORK/metadata/homology_audit_validation_report.txt"

printf 'homology_audit_recalculation=PASS\n'
du -sh "$AUDIT" "$WORK/null/same_ir_null_event_matches.tsv.gz"
