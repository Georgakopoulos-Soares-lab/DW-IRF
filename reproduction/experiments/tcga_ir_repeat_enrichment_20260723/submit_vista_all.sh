#!/usr/bin/env bash
set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/tcga_ir_repeat_enrichment_20260723"
OUT="${OUT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_ir_repeat_enrichment_20260723}"
TCGA_DIR="${TCGA_DIR:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/input/tcga_combined_variants_hg38}"
SHARD_COUNT="${SHARD_COUNT:-8}"
SHARD_CONCURRENCY="${SHARD_CONCURRENCY:-8}"

cd "$REPO"
mkdir -p "$EXP/logs" "$OUT"

test -s "$OUT/hg38_mutation_annotation_manifest.tsv"
test -s "$OUT/annotations/hg38_ir_arms.lifted_merged.bed"
test "$(find "$TCGA_DIR" -maxdepth 1 -type f -name '*.tsv' | wc -l)" -gt 0

mut_out=$(sbatch \
  --array="0-$((SHARD_COUNT - 1))%${SHARD_CONCURRENCY}" \
  --export=ALL,REPO="$REPO",OUT="$OUT",TCGA_DIR="$TCGA_DIR",SHARD_COUNT="$SHARD_COUNT" \
  "$EXP/submit_vista_mutation_shard.sh")
mut_id=$(awk '/Submitted batch job/ {print $4; exit}' <<< "$mut_out")

collect_out=$(sbatch \
  --dependency="afterok:${mut_id}" \
  --export=ALL,REPO="$REPO",OUT="$OUT" \
  "$EXP/submit_vista_collect.sh")
collect_id=$(awk '/Submitted batch job/ {print $4; exit}' <<< "$collect_out")

{
  echo "$mut_out"
  echo "$collect_out"
  echo "PREP_JOB=local_prepared_and_synced"
  echo "MUTATION_ARRAY_JOB=$mut_id"
  echo "COLLECT_JOB=$collect_id"
  echo "OUT=$OUT"
} | tee "$EXP/logs/submitted_jobs_$(date +%Y%m%d_%H%M%S).txt"
