#!/usr/bin/env bash
set -euo pipefail

: "${SLURM_JOB_ID:?SLURM_JOB_ID is required}"
: "${SLURM_NNODES:?SLURM_NNODES is required}"
: "${DW_IRF_MULTINODE_WORKER_IDS:?DW_IRF_MULTINODE_WORKER_IDS is required}"

# Configuration failures must stop the allocation instead of triggering the
# runtime requeue path intended for transient rank failures.
required_vars=(
  MANIFEST TACC_SCRIPT_DIR REPO_ROOT MODE DW_IRF_WORKER_SCRIPT
  DYNAMIC_QUEUE_FILE DYNAMIC_QUEUE_CURSOR DYNAMIC_QUEUE_LOCK DYNAMIC_CLAIM_ROOT
  RUN_PARALLELISM DW_IRF_MAX_CONCURRENT_D DW_IRF_CHAIN_FILTER_MODE
)
for name in "${required_vars[@]}"; do
  if [[ -z "${!name:-}" ]]; then
    echo "Missing required multinode driver variable: $name" >&2
    exit 2
  fi
done

if [[ -n "${TACC_SCRIPT_DIR:-}" ]]; then
  SCRIPT_DIR="$TACC_SCRIPT_DIR"
else
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi
RANK_SCRIPT="$SCRIPT_DIR/run_multinode_worker_rank.sh"
MAX_SECONDS="${DW_IRF_MULTINODE_MAX_SECONDS:-100800}"
AUTO_REQUEUE="${DW_IRF_MULTINODE_AUTO_REQUEUE:-1}"
CPUS_PER_RANK="${DW_IRF_MULTINODE_CPUS_PER_RANK:-56}"

IFS=',' read -r -a worker_ids <<< "$DW_IRF_MULTINODE_WORKER_IDS"
if (( ${#worker_ids[@]} != SLURM_NNODES )); then
  echo "Expected one worker ID per node: ids=${#worker_ids[@]} nodes=$SLURM_NNODES" >&2
  exit 2
fi

watchdog_pid=""
cleanup() {
  if [[ -n "$watchdog_pid" ]]; then
    kill "$watchdog_pid" 2>/dev/null || true
  fi
}
trap cleanup EXIT

if [[ "$AUTO_REQUEUE" == "1" ]]; then
  (
    sleep "$MAX_SECONDS"
    echo "multinode driver requeueing job $SLURM_JOB_ID after ${MAX_SECONDS}s"
    scontrol requeue "$SLURM_JOB_ID"
  ) &
  watchdog_pid=$!
fi

echo "multinode driver job=$SLURM_JOB_ID nodes=$SLURM_NNODES worker_ids=$DW_IRF_MULTINODE_WORKER_IDS"
set +e
srun \
  --nodes="$SLURM_NNODES" \
  --ntasks="$SLURM_NNODES" \
  --ntasks-per-node=1 \
  --cpus-per-task="$CPUS_PER_RANK" \
  --kill-on-bad-exit=0 \
  "$RANK_SCRIPT"
status=$?
set -e

if (( status != 0 )) && [[ "$AUTO_REQUEUE" == "1" ]]; then
  echo "multinode driver requeueing job $SLURM_JOB_ID after srun status=$status" >&2
  scontrol requeue "$SLURM_JOB_ID"
  sleep 5
  exit 0
fi
exit "$status"
