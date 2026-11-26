#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$SCRIPT_DIR/../../.." && pwd)}"
source "$SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy
OUTPUT_BASE="${OUTPUT_BASE:-$DW_IRF_RUN_ROOT/full_genome_sweep_vista}"
CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$REPO_ROOT/data/t2t_hs1/chromosomes}"
CHROM_FASTA_SUFFIX="${CHROM_FASTA_SUFFIX:-.hs1.fa}"
PREP_DIR="${PREP_DIR:-$OUTPUT_BASE/production_plan}"
ACCOUNT="${ACCOUNT:-${SBATCH_ACCOUNT:?Set SBATCH_ACCOUNT or ACCOUNT}}"
PARTITION="${PARTITION:-gg}"
RUN_PARALLELISM="${RUN_PARALLELISM:-48}"
MAX_ARRAY_RUNNING="${MAX_ARRAY_RUNNING:-4}"
WALLTIME="${WALLTIME:-12:00:00}"
COLLECT_WALLTIME="${COLLECT_WALLTIME:-04:00:00}"
TARGET_TASK_HOURS="${TARGET_TASK_HOURS:-4.5}"
NUM_BATCHES_PER_CHROM="${NUM_BATCHES_PER_CHROM:-}"
D_STEP="${D_STEP:-2000}"
BUILD_BINARY="${BUILD_BINARY:-1}"
COLLECT_DEPENDENCY_TYPE="${COLLECT_DEPENDENCY_TYPE:-afterok}"
CHROMS="${CHROMS:-chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY}"

dwirf_assert_scratch_path "OUTPUT_BASE" "$OUTPUT_BASE"
dwirf_check_scratch_space "$OUTPUT_BASE"
mkdir -p "$PREP_DIR" "$OUTPUT_BASE/logs"
dwirf_write_env_snapshot "$OUTPUT_BASE/submission_environment_snapshot.txt"
prepare_args=(
  "$SCRIPT_DIR/prepare_vista_global_sweep.py"
  --chrom-fasta-dir "$CHROM_FASTA_DIR" \
  --chrom-fasta-suffix "$CHROM_FASTA_SUFFIX" \
  --out-root "$PREP_DIR" \
  --d-step "$D_STEP" \
  --run-parallelism "$RUN_PARALLELISM" \
  --target-task-hours "$TARGET_TASK_HOURS" \
  --chroms "$CHROMS"
)
if [[ -n "$NUM_BATCHES_PER_CHROM" ]]; then
  prepare_args+=(--num-batches-per-chrom "$NUM_BATCHES_PER_CHROM")
else
  CALIBRATION_RUNS="${CALIBRATION_RUNS:-$REPO_ROOT/experiments/full_genome_sweep_vista_calibration/per_chrom_dup_cache/runs}"
  prepare_args+=(--calibration-runs "$CALIBRATION_RUNS")
fi
python3 "${prepare_args[@]}"

# Build once. Concurrent array tasks must never race while replacing the binary.
if [[ "$BUILD_BINARY" == "1" ]]; then
  make -C "$SCRIPT_DIR/../full_source" clean
  make -C "$SCRIPT_DIR/../full_source" \
    CC=/usr/bin/gcc CFLAGS=-O2 LDFLAGS=-lm dw_irf
fi

MANIFEST="$PREP_DIR/global_task_manifest.tsv"
task_count=$(( $(wc -l < "$MANIFEST") - 1 ))
if (( task_count < 1 )); then
  echo "Empty production manifest" >&2
  exit 2
fi
array_max=$((task_count - 1))

# Materialize per-chromosome D files expected by the compact collectors.
for CHROM in $CHROMS; do
  chrom_dir="$OUTPUT_BASE/dup_cache_only/$CHROM"
  mkdir -p "$chrom_dir"
  awk -F '\t' -v chrom="$CHROM" 'NR > 1 && $2 == chrom {print $4}' "$MANIFEST" |
    while read -r batch; do cat "$batch"; done |
    sort -n > "$chrom_dir/d_values_step${D_STEP}.txt"
done

exports="ALL,REPO_ROOT=$REPO_ROOT,TACC_SCRIPT_DIR=$SCRIPT_DIR,MANIFEST=$MANIFEST,MODE=dup_cache_only,OUTPUT_BASE=$OUTPUT_BASE,CHROM_FASTA_DIR=$CHROM_FASTA_DIR,CHROM_FASTA_SUFFIX=$CHROM_FASTA_SUFFIX,RUN_PARALLELISM=$RUN_PARALLELISM,W=1200,INTERVAL_SIZE=1200,TUPLE_INDEX=3,MIN_REPORT_ARM=1000,TIMEOUT_SECONDS=0,BUILD_FIRST=0,DW_IRF_SCRATCH_ROOT=$DW_IRF_SCRATCH_ROOT,DW_IRF_RUN_GROUP=$DW_IRF_RUN_GROUP,DW_IRF_RUN_ROOT=$DW_IRF_RUN_ROOT,DW_IRF_MAX_CONCURRENT_D=$DW_IRF_MAX_CONCURRENT_D,DW_IRF_MIN_FREE_SCRATCH_GB=$DW_IRF_MIN_FREE_SCRATCH_GB,DW_IRF_DRY_RUN=${DW_IRF_DRY_RUN:-0},DW_IRF_KEEP_BULKY_DIAGNOSTICS=$DW_IRF_KEEP_BULKY_DIAGNOSTICS,DW_IRF_VERBOSE_SHARED_CACHE_AUDIT=$DW_IRF_VERBOSE_SHARED_CACHE_AUDIT,DW_IRF_KEEP_RAW_STDOUT=$DW_IRF_KEEP_RAW_STDOUT,DW_IRF_KEEP_ALIGNIN_CANDIDATES=$DW_IRF_KEEP_ALIGNIN_CANDIDATES,DW_IRF_KEEP_ALIGNOUT_CALLS=$DW_IRF_KEEP_ALIGNOUT_CALLS"
array_out=$(sbatch \
  --account="$ACCOUNT" --partition="$PARTITION" \
  --job-name=dw_dup_global \
  --nodes=1 --ntasks=1 --cpus-per-task=56 --mem=0 \
  --time="$WALLTIME" --array="0-${array_max}%${MAX_ARRAY_RUNNING}" \
  --output="$OUTPUT_BASE/logs/slurm-array-%A_%a.out" \
  --export="$exports" \
  "$SCRIPT_DIR/run_vista_global_array_task.sh")
echo "$array_out"
array_job_id=$(awk '/Submitted batch job/ {id=$NF} END {print id}' <<< "$array_out")
if [[ -z "$array_job_id" ]]; then
  echo "Could not parse array job id from sbatch output above" >&2
  exit 3
fi

collect_out=$(sbatch \
  --account="$ACCOUNT" --partition="$PARTITION" \
  --job-name=dw_dup_collect_all \
  --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=0 \
  --time="$COLLECT_WALLTIME" --dependency="$COLLECT_DEPENDENCY_TYPE:$array_job_id" \
  --output="$OUTPUT_BASE/logs/slurm-collect-%j.out" \
  --export="ALL,REPO_ROOT=$REPO_ROOT,TACC_SCRIPT_DIR=$SCRIPT_DIR,MODE=dup_cache_only,OUTPUT_BASE=$OUTPUT_BASE,D_STEP=$D_STEP,MIN_REPORT_ARM=1000,CHROMS=$CHROMS,DW_IRF_SCRATCH_ROOT=$DW_IRF_SCRATCH_ROOT,DW_IRF_RUN_GROUP=$DW_IRF_RUN_GROUP,DW_IRF_RUN_ROOT=$DW_IRF_RUN_ROOT" \
  "$SCRIPT_DIR/collect_vista_global_sweep.sh")
echo "$collect_out"
collect_job_id=$(awk '/Submitted batch job/ {id=$NF} END {print id}' <<< "$collect_out")
if [[ -z "$collect_job_id" ]]; then
  echo "Could not parse collector job id from sbatch output above" >&2
  exit 3
fi

cat > "$OUTPUT_BASE/submission.json" <<EOF
{
  "array_job_id": "$array_job_id",
  "collector_job_id": "$collect_job_id",
  "task_count": $task_count,
  "max_array_running": $MAX_ARRAY_RUNNING,
  "run_parallelism": $RUN_PARALLELISM,
  "walltime": "$WALLTIME",
  "target_task_hours": $TARGET_TASK_HOURS,
  "num_batches_per_chrom": "${NUM_BATCHES_PER_CHROM:-calibration}",
  "d_step": $D_STEP,
  "chrom_fasta_suffix": "$CHROM_FASTA_SUFFIX",
  "chromosomes": "$CHROMS",
  "mode": "dup_cache_only",
  "raw_sequences_retained": false,
  "postprocessing": "minimum arm 1000 bp plus contained-call removal only"
}
EOF
echo "submission=$OUTPUT_BASE/submission.json"
