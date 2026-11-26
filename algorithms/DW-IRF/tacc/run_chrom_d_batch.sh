#!/usr/bin/env bash
set -euo pipefail

# Run one D-value batch for one chromosome/mode. Every D run still sees the
# full chromosome FASTA; only the D list is partitioned across Slurm tasks.

LOCAL_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${TACC_SCRIPT_DIR:-}" ]]; then
  SCRIPT_DIR="$TACC_SCRIPT_DIR"
elif [[ -x "$LOCAL_SCRIPT_DIR/run_one_d.sh" ]]; then
  SCRIPT_DIR="$LOCAL_SCRIPT_DIR"
else
  echo "TACC_SCRIPT_DIR must be exported when Slurm runs a copied batch script." >&2
  exit 2
fi
REPO_ROOT="${REPO_ROOT:-$(cd "$SCRIPT_DIR/../../.." && pwd)}"
TACC_SCRIPT_DIR="$SCRIPT_DIR"
export TACC_SCRIPT_DIR
source "$SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy

MODE="${MODE:?MODE is required: dup_cache_only}"
CHROM="${CHROM:?CHROM is required}"
BATCH_FILE="${BATCH_FILE:?BATCH_FILE is required}"

# A sweep can raise or lower concurrency between tasks without restarting its
# long-lived Slurm workers. Existing tasks retain the values they started with.
RUNTIME_TUNING_FILE="${DW_IRF_RUNTIME_TUNING_FILE:-}"
if [[ -z "$RUNTIME_TUNING_FILE" && -n "${MANIFEST:-}" ]]; then
  RUNTIME_TUNING_FILE="$(dirname "$(dirname "$MANIFEST")")/runtime_worker_tuning.env"
fi
if [[ -n "$RUNTIME_TUNING_FILE" && -s "$RUNTIME_TUNING_FILE" ]]; then
  # shellcheck source=/dev/null
  source "$RUNTIME_TUNING_FILE"
  echo "DW-IRF loaded runtime tuning from $RUNTIME_TUNING_FILE"
fi

RUN_PARALLELISM="${RUN_PARALLELISM:-$DW_IRF_MAX_CONCURRENT_D}"
if (( RUN_PARALLELISM > DW_IRF_MAX_CONCURRENT_D )); then
  echo "DW-IRF note: capping RUN_PARALLELISM=$RUN_PARALLELISM to DW_IRF_MAX_CONCURRENT_D=$DW_IRF_MAX_CONCURRENT_D"
  RUN_PARALLELISM="$DW_IRF_MAX_CONCURRENT_D"
fi
W="${W:-1200}"
INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${TUPLE_INDEX:-3}"
MIN_REPORT_ARM="${MIN_REPORT_ARM:-1000}"
PYTHON="${PYTHON:-python3}"
TIMEOUT_SECONDS="${TIMEOUT_SECONDS:-0}"
DW_IRF_ALLOW_TIMEOUTS="${DW_IRF_ALLOW_TIMEOUTS:-0}"
BUILD_FIRST="${BUILD_FIRST:-1}"

CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$REPO_ROOT/data/t2t_hs1/chromosomes}"
CHROM_FASTA_SUFFIX="${CHROM_FASTA_SUFFIX:-.hs1.fa}"
OUTPUT_BASE="${OUTPUT_BASE:-$DW_IRF_RUN_ROOT/full_genome_sweep_chrom_arrays}"
CHROM_DIR="$OUTPUT_BASE/$MODE/$CHROM"
CHROM_FASTA="$CHROM_FASTA_DIR/${CHROM}${CHROM_FASTA_SUFFIX}"
TASK_ID="${DW_IRF_TASK_ID:-${SLURM_ARRAY_TASK_ID:-local_$$}}"
TASK_OUTPUT_DIR="$CHROM_DIR/task_outputs/task_${TASK_ID}"
TASK_CALLS_TSV="$TASK_OUTPUT_DIR/parsed_calls.tsv"
TASK_STATUS_TSV="$TASK_OUTPUT_DIR/run_status.tsv"
TASK_APPEND_LOCK="$TASK_OUTPUT_DIR/append.lock"
TASK_MMAP_DIR="${TMPDIR:-$DW_IRF_RUN_ROOT/mmap_cache}"
TASK_MMAP_PATH="$TASK_MMAP_DIR/shared_${MODE}_${CHROM}_task_${TASK_ID}.mmap"
TASK_MARKER_ROOT="$TASK_MMAP_DIR/run_markers_${MODE}_${CHROM}_task_${TASK_ID}"
RESUME_COMPLETED_D="$TASK_OUTPUT_DIR/resume_completed_d.txt"
RESUME_BATCH_FILE="$TASK_OUTPUT_DIR/resume_pending_d.txt"
cleanup_task_mmap() {
  rm -f "$TASK_MMAP_PATH" 2>/dev/null || true
  rm -rf "$TASK_MARKER_ROOT" 2>/dev/null || true
  rm -f "$RESUME_COMPLETED_D" "$RESUME_BATCH_FILE" 2>/dev/null || true
}
trap cleanup_task_mmap EXIT

dwirf_assert_scratch_path "OUTPUT_BASE" "$OUTPUT_BASE"
dwirf_assert_scratch_path "chromosome output directory" "$CHROM_DIR"
dwirf_check_scratch_space "$OUTPUT_BASE"

mkdir -p "$CHROM_DIR/logs" "$TASK_OUTPUT_DIR" "$TASK_MMAP_DIR" "$TASK_MARKER_ROOT"
dwirf_write_env_snapshot "$TASK_OUTPUT_DIR/environment_snapshot.txt"
calls_header=$'raw_call_id\tD\tW\tinterval_size\tchrom\tleft_start\tleft_end\tright_start\tright_end\tarm_len_left\tarm_len_right\tmin_arm_len\tmean_arm_len\tspacer_len\tidentity\tindel_pct\tscore\torientation\tsource_run\tsource_line_id'
status_header=$'D\truntime_seconds\texit_code\tparsed_call_count\thostname\ttask_id'
run_batch_file="$BATCH_FILE"

# Preserve completed D values when a claimed task is retried. Failed rows are
# removed before rerunning so each D has one final status and one set of calls.
if [[ -s "$TASK_STATUS_TSV" && -s "$TASK_CALLS_TSV" ]]; then
  awk -F '\t' -v allow_timeouts="$DW_IRF_ALLOW_TIMEOUTS" '
    NR > 1 && ($3 == 0 || (allow_timeouts == 1 && $3 == 124)) && !seen[$1]++ {print $1}
  ' "$TASK_STATUS_TSV" > "$RESUME_COMPLETED_D"
else
  : > "$RESUME_COMPLETED_D"
fi

if [[ -s "$RESUME_COMPLETED_D" ]]; then
  status_tmp="$TASK_STATUS_TSV.resume.$$"
  calls_tmp="$TASK_CALLS_TSV.resume.$$"
  awk -F '\t' 'NR == FNR {keep[$1] = 1; next} FNR == 1 || ($1 in keep)' \
    "$RESUME_COMPLETED_D" "$TASK_STATUS_TSV" > "$status_tmp"
  awk -F '\t' 'NR == FNR {keep[$1] = 1; next} FNR == 1 || ($2 in keep)' \
    "$RESUME_COMPLETED_D" "$TASK_CALLS_TSV" > "$calls_tmp"
  mv "$status_tmp" "$TASK_STATUS_TSV"
  mv "$calls_tmp" "$TASK_CALLS_TSV"
  awk 'NR == FNR {done[$1] = 1; next} !($1 in done)' \
    "$RESUME_COMPLETED_D" "$BATCH_FILE" > "$RESUME_BATCH_FILE"
  run_batch_file="$RESUME_BATCH_FILE"
  echo "DW-IRF resume: retained $(wc -l < "$RESUME_COMPLETED_D") completed D values"
else
  printf '%s\n' "$calls_header" > "$TASK_CALLS_TSV"
  printf '%s\n' "$status_header" > "$TASK_STATUS_TSV"
fi
rm -f "$TASK_APPEND_LOCK"

export TASK_OUTPUT_DIR TASK_CALLS_TSV TASK_STATUS_TSV TASK_APPEND_LOCK
export RUN_MARKER_ROOT="$TASK_MARKER_ROOT"
echo "mode=$MODE chrom=$CHROM batch=$run_batch_file run_parallelism=$RUN_PARALLELISM"
echo "output_root=$CHROM_DIR"
echo "scratch_root=$DW_IRF_SCRATCH_ROOT run_root=$DW_IRF_RUN_ROOT copy_compact_to_work=$DW_IRF_COPY_COMPACT_TO_WORK"
if [[ "$DW_IRF_DRY_RUN" == "1" ]]; then
  echo "DW-IRF dry run: would execute D values from $BATCH_FILE with parallelism $RUN_PARALLELISM"
  exit 0
fi

cd "$REPO_ROOT"
if [[ "$BUILD_FIRST" == "1" ]]; then
  make -C "$TACC_SCRIPT_DIR/../full_source" dw_irf
fi

case "$MODE" in
  dup_cache_only)
    export DW_IRF_CAP_INWARD_ALIGNMENT=0
    export DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS=1
    export DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS="${DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS:-${DW_IRF_DUP_REJECTION_CACHE_RADIUS:-1200}}"
    export DW_IRF_DUP_REJECTION_CACHE_RADIUS="$DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS"
    export REPEAT_TYPE="${REPEAT_TYPE:-inverted}"
    ;;
  mirror)
    export DW_IRF_CAP_INWARD_ALIGNMENT=0
    export DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS=1
    export DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS="${DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS:-${DW_IRF_DUP_REJECTION_CACHE_RADIUS:-1200}}"
    export DW_IRF_DUP_REJECTION_CACHE_RADIUS="$DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS"
    export REPEAT_TYPE=mirror
    ;;
  *)
    echo "Unknown MODE: $MODE" >&2
    exit 2
    ;;
esac

export DW_IRF_MIN_REPORT_ARM="$MIN_REPORT_ARM"
export DW_IRF_POST_ALIGNOUT_CONTAINMENT="${DW_IRF_POST_ALIGNOUT_CONTAINMENT:-1}"
export DW_IRF_TUPLE_INDEX="$TUPLE_INDEX"
export DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER="${DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER:-1}"
export DW_IRF_SHARED_IR_CACHE_MODE=shared
export DW_IRF_USE_SHARED_MMAP=1
export DW_IRF_KEEP_MMAP=1
export DW_IRF_KEEP_FAILED_MMAP=1
export DW_IRF_SHARED_IR_CACHE_MMAP_PATH="$TASK_MMAP_PATH"

export REPO_ROOT
export FASTA="$CHROM_FASTA"
export OUTPUT_ROOT="$CHROM_DIR"
export W INTERVAL_SIZE TUPLE_INDEX PYTHON CHROM TIMEOUT_SECONDS DW_IRF_ALLOW_TIMEOUTS
export BUILD_FIRST=0

if [[ -s "$run_batch_file" ]]; then
  xargs -n 1 -P "$RUN_PARALLELISM" "$SCRIPT_DIR/run_one_d.sh" < "$run_batch_file"
fi
cleanup_task_mmap

timed_out_runs=$(awk -F '\t' 'NR > 1 && $3 == 124 {count++} END {print count+0}' "$TASK_STATUS_TSV")
successful_runs=$(awk -F '\t' 'NR > 1 && $3 == 0 {count++} END {print count+0}' "$TASK_STATUS_TSV")
if [[ "$DW_IRF_ALLOW_TIMEOUTS" == "1" ]]; then
  failed_runs=$(awk -F '\t' 'NR > 1 && $3 != 0 && $3 != 124 {count++} END {print count+0}' "$TASK_STATUS_TSV")
else
  failed_runs=$(awk -F '\t' 'NR > 1 && $3 != 0 {count++} END {print count+0}' "$TASK_STATUS_TSV")
fi
completed_runs=$(awk 'END {print NR-1}' "$TASK_STATUS_TSV")
cat > "$TASK_OUTPUT_DIR/task_summary.json" <<EOF
{
  "chrom": "$CHROM",
  "mode": "$MODE",
  "task_id": "$TASK_ID",
  "batch_file": "$BATCH_FILE",
  "completed_d_runs": $completed_runs,
  "successful_d_runs": $successful_runs,
  "timed_out_d_runs": $timed_out_runs,
  "failed_d_runs": $failed_runs,
  "coordinate_output": "$TASK_CALLS_TSV",
  "per_d_directories_retained": false,
  "per_d_marker_files_retained": false,
  "alignment_sequences_retained": false,
  "shared_mmap_per_task": true,
  "shared_mmap_path_removed_after_task": "$TASK_MMAP_PATH"
}
EOF

if [[ "$failed_runs" -ne 0 ]]; then
  echo "Task completed all D values but recorded $failed_runs failed runs" >&2
  exit 1
fi
if [[ "$timed_out_runs" -ne 0 ]]; then
  echo "Task completed with $timed_out_runs D runs capped at ${TIMEOUT_SECONDS}s; resolved prefix calls were retained" >&2
fi
