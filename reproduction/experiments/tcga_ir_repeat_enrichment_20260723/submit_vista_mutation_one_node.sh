#!/usr/bin/env bash
#SBATCH -J tcga_mut_ir_1n
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 00:20:00

set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/tcga_ir_repeat_enrichment_20260723"
OUT="${OUT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_ir_repeat_enrichment_20260723}"
TCGA_DIR="${TCGA_DIR:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/input/tcga_combined_variants_hg38}"
SHARD_COUNT="${SHARD_COUNT:-8}"

mkdir -p "$EXP/logs" "$OUT/mutation_shards"
cd "$REPO"

echo "TCGA dir: $TCGA_DIR exists=$(test -d "$TCGA_DIR" && echo yes || echo no) count=$(find "$TCGA_DIR" -maxdepth 1 -type f -name '*.tsv' | wc -l)"
echo "Starting $SHARD_COUNT shards on $(hostname) at $(date)"

pids=()
for shard_index in $(seq 0 $((SHARD_COUNT - 1))); do
  (
    export SLURM_ARRAY_TASK_ID="$shard_index"
    bash "$EXP/submit_vista_mutation_shard.sh"
  ) &
  pids+=("$!")
done

status=0
for pid in "${pids[@]}"; do
  wait "$pid" || status=1
done

echo "Finished shards at $(date) status=$status"
exit "$status"
