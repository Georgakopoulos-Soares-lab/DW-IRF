#!/usr/bin/env bash
set -euo pipefail

MANIFEST="${MANIFEST:?MANIFEST is required}"
WORKER_ID="${WORKER_ID:?WORKER_ID is required}"
N_WORKERS="${N_WORKERS:?N_WORKERS is required}"
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:?TACC_SCRIPT_DIR is required}"
WORKER_MAX_SECONDS="${WORKER_MAX_SECONDS:-100800}"
AUTO_REQUEUE="${AUTO_REQUEUE:-0}"
RETRY_RUN_PARALLELISM="${RETRY_RUN_PARALLELISM:-}"
PYTHON="${PYTHON:-python3}"

start_epoch=$(date +%s)
requeue_watchdog_pid=""
requeue_marker="${TMPDIR:-/tmp}/dw_irf_requeue_${SLURM_JOB_ID:-manual}"

request_requeue() {
  [[ "$AUTO_REQUEUE" == "1" && -n "${SLURM_JOB_ID:-}" ]] || return 0
  # The marker prevents the main loop and watchdog from racing each other.
  if mkdir "$requeue_marker" 2>/dev/null; then
    echo "worker $WORKER_ID requeueing job $SLURM_JOB_ID to resume remaining tasks"
    scontrol requeue "$SLURM_JOB_ID"
  fi
}

cleanup_requeue_watchdog() {
  if [[ -n "$requeue_watchdog_pid" ]]; then
    kill "$requeue_watchdog_pid" 2>/dev/null || true
  fi
}

if [[ "$AUTO_REQUEUE" == "1" && -n "${SLURM_JOB_ID:-}" ]]; then
  rm -rf "$requeue_marker"
  (
    sleep "$WORKER_MAX_SECONDS"
    request_requeue
  ) &
  requeue_watchdog_pid=$!
  trap cleanup_requeue_watchdog EXIT
fi

task_complete() {
  local summary="$1"
  local expected="$2"
  [[ -s "$summary" ]] || return 1
  "$PYTHON" - "$summary" "$expected" <<'PY'
import json, sys
path, expected = sys.argv[1], int(sys.argv[2])
try:
    data = json.load(open(path))
except Exception:
    raise SystemExit(1)
ok = int(data.get("failed_d_runs", 1) or 0) == 0 and int(data.get("completed_d_runs", 0) or 0) == expected
raise SystemExit(0 if ok else 1)
PY
}

run_task() {
    local task_id="$1"
    local row species chrom batch_file n_d_values output_base summary task_parallelism
    row=$(awk -F '\t' -v target="$task_id" 'NR > 1 && $1 == target {print; exit}' "$MANIFEST")
    if [[ -z "$row" ]]; then
      echo "No manifest row for task $task_id" >&2
      return 2
    fi
    IFS=$'\t' read -r _ species chrom _ batch_file n_d_values output_base _ _ _ <<< "$row"
    summary="$output_base/dup_cache_only/$chrom/task_outputs/task_${task_id}/task_summary.json"
    if task_complete "$summary" "$n_d_values"; then
      echo "worker $WORKER_ID skip completed task $task_id $species $chrom"
      return 0
    fi

    task_parallelism="${RUN_PARALLELISM:-1}"
    if [[ -s "$summary" && -n "$RETRY_RUN_PARALLELISM" ]]; then
      task_parallelism="$RETRY_RUN_PARALLELISM"
      echo "worker $WORKER_ID retrying failed task $task_id with parallelism=$task_parallelism"
    fi

    echo "worker $WORKER_ID running task $task_id $species $chrom batch=$batch_file n_d_values=$n_d_values parallelism=$task_parallelism"
    TASK_ID="$task_id" \
      MANIFEST="$MANIFEST" \
      RUN_PARALLELISM="$task_parallelism" \
      DW_IRF_MAX_CONCURRENT_D="$task_parallelism" \
      "$TACC_SCRIPT_DIR/run_vista_global_array_task.sh"
}

if [[ -n "${DYNAMIC_QUEUE_FILE:-}" ]]; then
  : "${DYNAMIC_QUEUE_CURSOR:?DYNAMIC_QUEUE_CURSOR is required}"
  : "${DYNAMIC_QUEUE_LOCK:?DYNAMIC_QUEUE_LOCK is required}"
  : "${DYNAMIC_CLAIM_ROOT:?DYNAMIC_CLAIM_ROOT is required}"
  claim_file="$DYNAMIC_CLAIM_ROOT/worker_${WORKER_ID}.task"

  claim_next_task() {
    if [[ -s "$claim_file" ]]; then
      head -n 1 "$claim_file"
      return 0
    fi
    (
      flock -x 9
      local cursor total next task_id
      cursor=$(head -n 1 "$DYNAMIC_QUEUE_CURSOR")
      cursor="${cursor:-0}"
      total=$(wc -l < "$DYNAMIC_QUEUE_FILE")
      if (( cursor >= total )); then
        exit 1
      fi
      next=$((cursor + 1))
      task_id=$(sed -n "${next}p" "$DYNAMIC_QUEUE_FILE")
      if [[ -z "$task_id" ]]; then
        exit 2
      fi
      printf '%s\n' "$next" > "$DYNAMIC_QUEUE_CURSOR"
      printf '%s\n' "$task_id" > "$claim_file"
      printf '%s\n' "$task_id"
    ) 9>"$DYNAMIC_QUEUE_LOCK"
  }

  while true; do
    now=$(date +%s)
    elapsed=$((now - start_epoch))
    if (( elapsed >= WORKER_MAX_SECONDS )); then
      echo "worker $WORKER_ID stopping after ${elapsed}s before next queue claim"
      request_requeue
      exit 0
    fi

    if ! task_id=$(claim_next_task); then
      echo "worker $WORKER_ID exhausted dynamic queue"
      exit 0
    fi
    if run_task "$task_id"; then
      rm -f "$claim_file"
    else
      status=$?
      echo "worker $WORKER_ID failed task $task_id with status $status; preserving claim for requeue" >&2
      if [[ "$AUTO_REQUEUE" == "1" && -n "${SLURM_JOB_ID:-}" ]]; then
        request_requeue
        sleep 5
        exit 0
      fi
      exit "$status"
    fi
  done
else
  # Compatibility path for older/manual launches without a shared queue.
  awk -F '\t' -v wid="$WORKER_ID" -v n="$N_WORKERS" 'NR > 1 && ($1 % n) == wid {print $1}' "$MANIFEST" |
    while read -r task_id; do
      run_task "$task_id"
    done
fi
