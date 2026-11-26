#!/usr/bin/env bash
set -euo pipefail

: "${DW_IRF_WORKER_SCRIPT:?DW_IRF_WORKER_SCRIPT is required}"
: "${DW_IRF_MULTINODE_WORKER_IDS:?DW_IRF_MULTINODE_WORKER_IDS is required}"
: "${SLURM_PROCID:?SLURM_PROCID is required}"

# Fail before entering the restart loop if a submission omitted the production
# sweep environment. Otherwise a configuration error would retry forever.
required_vars=(
  MANIFEST TACC_SCRIPT_DIR REPO_ROOT MODE
  DYNAMIC_QUEUE_FILE DYNAMIC_QUEUE_CURSOR DYNAMIC_QUEUE_LOCK DYNAMIC_CLAIM_ROOT
  RUN_PARALLELISM DW_IRF_MAX_CONCURRENT_D DW_IRF_CHAIN_FILTER_MODE
)
for name in "${required_vars[@]}"; do
  if [[ -z "${!name:-}" ]]; then
    echo "Missing required multinode worker variable: $name" >&2
    exit 2
  fi
done

IFS=',' read -r -a worker_ids <<< "$DW_IRF_MULTINODE_WORKER_IDS"
if (( SLURM_PROCID >= ${#worker_ids[@]} )); then
  echo "No worker ID for Slurm rank $SLURM_PROCID" >&2
  exit 2
fi
worker_id="${worker_ids[$SLURM_PROCID]}"

# Running ranks use node-local script copies. Repository updates made after
# launch therefore cannot alter a shell that is paused inside a long D run.
snapshot_root="${TMPDIR:-/tmp}/dw_irf_worker_snapshot_${SLURM_JOB_ID}_${SLURM_PROCID}"
snapshot_tacc="$snapshot_root/tacc"
snapshot_worker="$snapshot_root/run_nonhuman_primate_global_worker.sh"
rm -rf "$snapshot_root"
mkdir -p "$snapshot_tacc"
cp -a "${TACC_SCRIPT_DIR:?TACC_SCRIPT_DIR is required}/." "$snapshot_tacc/"
cp "$DW_IRF_WORKER_SCRIPT" "$snapshot_worker"
chmod +x "$snapshot_worker" "$snapshot_tacc"/*.sh

export TACC_SCRIPT_DIR="$snapshot_tacc"
export WORKER_ID="$worker_id"
export AUTO_REQUEUE=0
# The multinode driver owns the walltime watchdog and coordinated requeue.
export WORKER_MAX_SECONDS=2147483647

echo "multinode rank=$SLURM_PROCID worker_id=$WORKER_ID host=$(hostname) scripts=$snapshot_root"
echo "multinode config mode=$MODE chain_filter=$DW_IRF_CHAIN_FILTER_MODE parallelism=$RUN_PARALLELISM repo=$REPO_ROOT"

while true; do
  set +e
  "$snapshot_worker"
  status=$?
  set -e
  if (( status == 0 )); then
    exit 0
  fi
  echo "multinode rank=$SLURM_PROCID worker_id=$WORKER_ID restarting after status=$status" >&2
  sleep 10
done
