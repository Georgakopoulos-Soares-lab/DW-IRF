#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXP_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$EXP_DIR/../.." && pwd)}"
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:-${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/tacc}"

NUCLEAR_TSV="${NUCLEAR_TSV:-$EXP_DIR/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"
DATA_ROOT="${DATA_ROOT:-$REPO_ROOT/data/t2t_primates_primary}"
OUTPUT_ROOT="${OUTPUT_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/t2t_primate_dwirf_comparison_20260913_global_chunks}"
ACCOUNT="${ACCOUNT:-${SBATCH_ACCOUNT:?Set SBATCH_ACCOUNT or ACCOUNT}}"
PARTITION="${PARTITION:-gg}"
RUN_PARALLELISM="${RUN_PARALLELISM:-48}"
DW_IRF_MAX_CONCURRENT_D="${DW_IRF_MAX_CONCURRENT_D:-48}"
ARRAY_CHUNK_SIZE="${ARRAY_CHUNK_SIZE:-1000}"
MAX_ARRAY_RUNNING_PER_CHUNK="${MAX_ARRAY_RUNNING_PER_CHUNK:-1}"
NUM_BATCHES_PER_CHROM="${NUM_BATCHES_PER_CHROM:-256}"
D_STEP="${D_STEP:-2000}"
WALLTIME="${WALLTIME:-12:00:00}"
COLLECT_WALLTIME="${COLLECT_WALLTIME:-08:00:00}"
SPECIES_FILTER="${SPECIES_FILTER:-}"

mkdir -p "$OUTPUT_ROOT/logs"

python3 "$SCRIPT_DIR/prepare_nonhuman_primate_global_chunks.py" \
  --nuclear-tsv "$NUCLEAR_TSV" \
  --data-root "$DATA_ROOT" \
  --output-root "$OUTPUT_ROOT" \
  --d-step "$D_STEP" \
  --num-batches-per-chrom "$NUM_BATCHES_PER_CHROM" \
  --array-chunk-size "$ARRAY_CHUNK_SIZE" \
  --species-filter "$SPECIES_FILTER"

# Build once before arrays can start.
make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" clean
make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" \
  CC=/usr/bin/gcc CFLAGS=-O2 LDFLAGS=-lm dw_irf

MANIFEST="$OUTPUT_ROOT/production_plan/global_task_manifest.tsv"
CHUNKS="$OUTPUT_ROOT/production_plan/array_chunks.tsv"
if [[ ! -s "$MANIFEST" || ! -s "$CHUNKS" ]]; then
  echo "Missing global manifest/chunk table under $OUTPUT_ROOT/production_plan" >&2
  exit 2
fi

submission="$OUTPUT_ROOT/submitted_array_chunks.tsv"
printf "chunk_index\ttask_start\ttask_end\tarray_size\tarray_job_id\n" > "$submission"
array_job_ids=()

while IFS=$'\t' read -r chunk_index task_start task_end array_size; do
  [[ "$chunk_index" == "chunk_index" ]] && continue
  chunk_index="${chunk_index//$'\r'/}"
  task_start="${task_start//$'\r'/}"
  task_end="${task_end//$'\r'/}"
  array_size="${array_size//$'\r'/}"
  array_max=$((array_size - 1))
  exports="ALL,REPO_ROOT=$REPO_ROOT,TACC_SCRIPT_DIR=$TACC_SCRIPT_DIR,MANIFEST=$MANIFEST,TASK_OFFSET=$task_start,MODE=dup_cache_only,RUN_PARALLELISM=$RUN_PARALLELISM,W=1200,INTERVAL_SIZE=1200,TUPLE_INDEX=3,MIN_REPORT_ARM=1000,TIMEOUT_SECONDS=0,BUILD_FIRST=0,DW_IRF_SCRATCH_ROOT=${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}},DW_IRF_RUN_GROUP=${DW_IRF_RUN_GROUP:-t2t_primate_dwirf_global_chunks_20260913},DW_IRF_RUN_ROOT=${DW_IRF_RUN_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/t2t_primate_dwirf_global_chunks_20260913},DW_IRF_MAX_CONCURRENT_D=$DW_IRF_MAX_CONCURRENT_D,DW_IRF_MIN_FREE_SCRATCH_GB=${DW_IRF_MIN_FREE_SCRATCH_GB:-200},DW_IRF_DRY_RUN=${DW_IRF_DRY_RUN:-0},DW_IRF_KEEP_BULKY_DIAGNOSTICS=${DW_IRF_KEEP_BULKY_DIAGNOSTICS:-0},DW_IRF_VERBOSE_SHARED_CACHE_AUDIT=${DW_IRF_VERBOSE_SHARED_CACHE_AUDIT:-0},DW_IRF_KEEP_RAW_STDOUT=${DW_IRF_KEEP_RAW_STDOUT:-0},DW_IRF_KEEP_ALIGNIN_CANDIDATES=${DW_IRF_KEEP_ALIGNIN_CANDIDATES:-0},DW_IRF_KEEP_ALIGNOUT_CALLS=${DW_IRF_KEEP_ALIGNOUT_CALLS:-0}"
  out=$(sbatch \
    --account="$ACCOUNT" \
    --partition="$PARTITION" \
    --job-name="dw_prim_global_${chunk_index}" \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task=56 \
    --mem=0 \
    --time="$WALLTIME" \
    --array="0-${array_max}%${MAX_ARRAY_RUNNING_PER_CHUNK}" \
    --output="$OUTPUT_ROOT/logs/slurm-array-${chunk_index}-%A_%a.out" \
    --export="$exports" \
    "$TACC_SCRIPT_DIR/run_vista_global_array_task.sh")
  echo "$out"
  job_id=$(awk '/Submitted batch job/ {id=$NF} END {print id}' <<< "$out")
  if [[ -z "$job_id" ]]; then
    echo "Could not parse array job id for chunk $chunk_index" >&2
    exit 3
  fi
  array_job_ids+=("$job_id")
  printf "%s\t%s\t%s\t%s\t%s\n" "$chunk_index" "$task_start" "$task_end" "$array_size" "$job_id" >> "$submission"
done < "$CHUNKS"

if [[ "${#array_job_ids[@]}" -eq 0 ]]; then
  echo "No array chunks were submitted" >&2
  exit 3
fi

dependency=$(IFS=:; echo "${array_job_ids[*]}")
collect_out=$(sbatch \
  --account="$ACCOUNT" \
  --partition="$PARTITION" \
  --job-name="dw_prim_collect_all" \
  --nodes=1 \
  --ntasks=1 \
  --cpus-per-task=8 \
  --mem=0 \
  --time="$COLLECT_WALLTIME" \
  --dependency="afterok:$dependency" \
  --output="$OUTPUT_ROOT/logs/slurm-collect-%j.out" \
  --export="ALL,REPO_ROOT=$REPO_ROOT,TACC_SCRIPT_DIR=$TACC_SCRIPT_DIR,NUCLEAR_TSV=$NUCLEAR_TSV,OUTPUT_ROOT=$OUTPUT_ROOT,MODE=dup_cache_only,D_STEP=$D_STEP,MIN_REPORT_ARM=1000,SPECIES_FILTER=$SPECIES_FILTER,DW_IRF_SCRATCH_ROOT=${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}},DW_IRF_RUN_GROUP=${DW_IRF_RUN_GROUP:-t2t_primate_dwirf_global_chunks_20260913},DW_IRF_RUN_ROOT=${DW_IRF_RUN_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/t2t_primate_dwirf_global_chunks_20260913}" \
  "$SCRIPT_DIR/collect_nonhuman_primate_global_chunks.sh")
echo "$collect_out"
collector_job_id=$(awk '/Submitted batch job/ {id=$NF} END {print id}' <<< "$collect_out")
if [[ -z "$collector_job_id" ]]; then
  echo "Could not parse collector job id" >&2
  exit 3
fi

cat > "$OUTPUT_ROOT/submission.json" <<EOF
{
  "manifest": "$MANIFEST",
  "chunk_table": "$CHUNKS",
  "chunk_count": ${#array_job_ids[@]},
  "collector_job_id": "$collector_job_id",
  "run_parallelism": $RUN_PARALLELISM,
  "max_array_running_per_chunk": $MAX_ARRAY_RUNNING_PER_CHUNK,
  "num_batches_per_chrom": $NUM_BATCHES_PER_CHROM,
  "array_chunk_size": $ARRAY_CHUNK_SIZE,
  "walltime": "$WALLTIME",
  "collector_walltime": "$COLLECT_WALLTIME",
  "d_step": $D_STEP
}
EOF
echo "submission=$OUTPUT_ROOT/submission.json"
