#!/usr/bin/env bash
set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/tcga_ir_repeat_enrichment_20260723"
OUT="${OUT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_ir_repeat_enrichment_hg38_native_20261005}"
WORK_OUT="${WORK_OUT:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_ir_repeat_enrichment_hg38_native_20261005}"
TCGA_DIR="${TCGA_DIR:-${DWIRF_TCGA_SNV_DIR:-$PWD/data/tcga_snv}}"
SHARD_COUNT="${SHARD_COUNT:-8}"
SHARD_CONCURRENCY="${SHARD_CONCURRENCY:-8}"
MUTATION_TIME="${MUTATION_TIME:-00:15:00}"
COLLECT_TIME="${COLLECT_TIME:-00:10:00}"

cd "$REPO"
mkdir -p "$EXP/logs" "$OUT"

if [[ ! -s "$OUT/hg38_mutation_annotation_manifest.tsv" || ! -s "$OUT/annotations/hg38_ir_arms.native_merged.bed" ]]; then
  "$EXP/submit_vista_prepare_native_hg38.sh"
fi
test -s "$OUT/hg38_mutation_annotation_manifest.tsv"
test -s "$OUT/annotations/hg38_ir_arms.native_merged.bed"
test "$(find "$TCGA_DIR" -maxdepth 1 -type f -name '*.tsv' | wc -l)" -gt 0

mut_out=$(sbatch \
  --time="$MUTATION_TIME" \
  --array="0-$((SHARD_COUNT - 1))%${SHARD_CONCURRENCY}" \
  --export=ALL,REPO="$REPO",OUT="$OUT",TCGA_DIR="$TCGA_DIR",SHARD_COUNT="$SHARD_COUNT" \
  "$EXP/submit_vista_mutation_shard.sh")
mut_id=$(awk '/Submitted batch job/ {print $4; exit}' <<< "$mut_out")

collect_out=$(sbatch \
  --time="$COLLECT_TIME" \
  --dependency="afterok:${mut_id}" \
  --export=ALL,REPO="$REPO",OUT="$OUT",WORK_OUT="$WORK_OUT" \
  "$EXP/submit_vista_collect.sh")
collect_id=$(awk '/Submitted batch job/ {print $4; exit}' <<< "$collect_out")

{
  echo "$mut_out"
  echo "$collect_out"
  echo "PREP_JOB=local_native_hg38_prepared"
  echo "MUTATION_ARRAY_JOB=$mut_id"
  echo "COLLECT_JOB=$collect_id"
  echo "MUTATION_TIME=$MUTATION_TIME"
  echo "COLLECT_TIME=$COLLECT_TIME"
  echo "OUT=$OUT"
  echo "WORK_OUT=$WORK_OUT"
  echo "TCGA_DIR=$TCGA_DIR"
} | tee "$EXP/logs/submitted_native_hg38_jobs_$(date +%Y%m%d_%H%M%S).txt"
