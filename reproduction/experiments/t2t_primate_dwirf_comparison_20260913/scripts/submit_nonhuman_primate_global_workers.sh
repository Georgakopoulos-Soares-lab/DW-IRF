#!/usr/bin/env bash
set -euo pipefail

LAUNCH_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LAUNCH_EXP_DIR="$(cd "$LAUNCH_SCRIPT_DIR/.." && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$LAUNCH_EXP_DIR/../.." && pwd)}"
SCRIPT_DIR="$REPO_ROOT/experiments/t2t_primate_dwirf_comparison_20260913/scripts"
EXP_DIR="$REPO_ROOT/experiments/t2t_primate_dwirf_comparison_20260913"
if [[ ! -d "$SCRIPT_DIR" ]]; then
  echo "Missing experiment script directory: $SCRIPT_DIR" >&2
  exit 2
fi
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:-${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/tacc}"
FILTER_CONFIG="${FILTER_CONFIG:-$EXP_DIR/config/production_chain_side_filter.env}"

if [[ ! -s "$FILTER_CONFIG" ]]; then
  echo "Missing production filter config: $FILTER_CONFIG" >&2
  exit 2
fi
# shellcheck source=/dev/null
source "$FILTER_CONFIG"

NUCLEAR_TSV="${NUCLEAR_TSV:-$EXP_DIR/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"
DATA_ROOT="${DATA_ROOT:-$REPO_ROOT/data/t2t_primates_primary}"
OUTPUT_ROOT="${OUTPUT_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/t2t_primate_dwirf_comparison_20260913_global_chunks}"
ACCOUNT="${ACCOUNT:-${SBATCH_ACCOUNT:?Set SBATCH_ACCOUNT or ACCOUNT}}"
PARTITION="${PARTITION:-gg}"
WORKER_TUNING_CONFIG="${WORKER_TUNING_CONFIG:-$TACC_SCRIPT_DIR/vista_worker_tuning.env}"
if [[ -s "$WORKER_TUNING_CONFIG" ]]; then
  # shellcheck source=/dev/null
  source "$WORKER_TUNING_CONFIG"
fi
RUN_PARALLELISM="${RUN_PARALLELISM:-48}"
DW_IRF_MAX_CONCURRENT_D="${DW_IRF_MAX_CONCURRENT_D:-48}"
RETRY_RUN_PARALLELISM="${RETRY_RUN_PARALLELISM:-$RUN_PARALLELISM}"
# Vista currently runs only 20 gg jobs per user at once; keep future waves aligned
# with the active slot count so modulo assignment stays simple and resumable.
N_WORKERS="${N_WORKERS:-20}"
WORKER_MAX_SECONDS="${WORKER_MAX_SECONDS:-100800}"
AUTO_REQUEUE="${AUTO_REQUEUE:-0}"
NUM_BATCHES_PER_CHROM="${NUM_BATCHES_PER_CHROM:-256}"
ARRAY_CHUNK_SIZE="${ARRAY_CHUNK_SIZE:-1000}"
D_STEP="${D_STEP:-2000}"
WALLTIME="${WALLTIME:-30:00:00}"
TIMEOUT_SECONDS="${TIMEOUT_SECONDS:-0}"
DW_IRF_ALLOW_TIMEOUTS="${DW_IRF_ALLOW_TIMEOUTS:-0}"
SPECIES_FILTER="${SPECIES_FILTER:-}"
DEFER_TASK_KEYS="${DEFER_TASK_KEYS:-}"
FORCE_PREP="${FORCE_PREP:-0}"
DW_IRF_ALLOW_REPLAN_TOUCHED="${DW_IRF_ALLOW_REPLAN_TOUCHED:-0}"
AUTO_CHAIN="${AUTO_CHAIN:-0}"
CHAIN_WAVE_INDEX="${CHAIN_WAVE_INDEX:-0}"
CHAIN_MAX_WAVES="${CHAIN_MAX_WAVES:-12}"
CHAIN_MAX_FAILED_TASKS="${CHAIN_MAX_FAILED_TASKS:-50}"

FILTER_EXPORTS="DW_IRF_CHAIN_FILTER_MODE=$DW_IRF_CHAIN_FILTER_MODE,DW_IRF_CHAIN_SIDE_THROTTLE=$DW_IRF_CHAIN_SIDE_THROTTLE,DW_IRF_CHAIN_SIDE_PROBE_MODE=$DW_IRF_CHAIN_SIDE_PROBE_MODE,DW_IRF_CHAIN_SIDE_FAILURE_ACTIVATE_COUNT=$DW_IRF_CHAIN_SIDE_FAILURE_ACTIVATE_COUNT,DW_IRF_CHAIN_SIDE_PROBE_MIN_BP=$DW_IRF_CHAIN_SIDE_PROBE_MIN_BP,DW_IRF_CHAIN_SIDE_PROBE_MAX_BP=$DW_IRF_CHAIN_SIDE_PROBE_MAX_BP,DW_IRF_CHAIN_SIDE_PROBE_FAILURE_WEIGHT=$DW_IRF_CHAIN_SIDE_PROBE_FAILURE_WEIGHT,DW_IRF_CHAIN_SIDE_FAILURE_MAX_SCORE=$DW_IRF_CHAIN_SIDE_FAILURE_MAX_SCORE,DW_IRF_CHAIN_SIDE_EXTENSION_MIN_ARM=$DW_IRF_CHAIN_SIDE_EXTENSION_MIN_ARM,DW_IRF_CHAIN_SIDE_EXTENSION_MIN_BP=$DW_IRF_CHAIN_SIDE_EXTENSION_MIN_BP,DW_IRF_CHAIN_SIDE_EXTENSION_CREDIT=$DW_IRF_CHAIN_SIDE_EXTENSION_CREDIT,DW_IRF_CHAIN_SIDE_FRONTIER_BIN_BP=$DW_IRF_CHAIN_SIDE_FRONTIER_BIN_BP,DW_IRF_CHAIN_SIDE_FRONTIER_PROBES_PER_BIN=$DW_IRF_CHAIN_SIDE_FRONTIER_PROBES_PER_BIN"

mkdir -p "$OUTPUT_ROOT/logs"
if [[ -s "$WORKER_TUNING_CONFIG" ]]; then
  cp "$WORKER_TUNING_CONFIG" "$OUTPUT_ROOT/runtime_worker_tuning.env"
fi
MANIFEST="$OUTPUT_ROOT/production_plan/global_task_manifest.tsv"

if [[ "$FORCE_PREP" == "1" || ! -s "$MANIFEST" ]]; then
  existing_task_output=""
  if [[ "$FORCE_PREP" == "1" && "$DW_IRF_ALLOW_REPLAN_TOUCHED" != "1" ]]; then
    existing_task_output=$(find "$OUTPUT_ROOT" -path '*/task_outputs/task_*/*' -type f -print -quit 2>/dev/null || true)
  fi
  if [[ -n "$existing_task_output" ]]; then
    echo "Refusing FORCE_PREP because task outputs already exist under $OUTPUT_ROOT." >&2
    echo "Use the contiguous migration utility or explicitly set DW_IRF_ALLOW_REPLAN_TOUCHED=1." >&2
    exit 2
  fi
  python3 "$SCRIPT_DIR/prepare_nonhuman_primate_global_chunks.py" \
    --nuclear-tsv "$NUCLEAR_TSV" \
    --data-root "$DATA_ROOT" \
    --output-root "$OUTPUT_ROOT" \
    --d-step "$D_STEP" \
    --num-batches-per-chrom "$NUM_BATCHES_PER_CHROM" \
    --array-chunk-size "$ARRAY_CHUNK_SIZE" \
    --species-filter "$SPECIES_FILTER"
fi

# Build one queue of incomplete tasks for this worker wave. Workers claim from
# it under flock, so fast workers continue helping instead of being pinned to a
# fixed task_id modulo partition.
QUEUE_RUN_ID="${QUEUE_RUN_ID:-${SLURM_JOB_ID:-manual}_$(date +%Y%m%d_%H%M%S)}"
DYNAMIC_QUEUE_ROOT="${DYNAMIC_QUEUE_ROOT:-$OUTPUT_ROOT/worker_queues/$QUEUE_RUN_ID}"
DYNAMIC_QUEUE_FILE="$DYNAMIC_QUEUE_ROOT/incomplete_task_ids.txt"
DYNAMIC_QUEUE_CURSOR="$DYNAMIC_QUEUE_ROOT/next_index.txt"
DYNAMIC_QUEUE_LOCK="$DYNAMIC_QUEUE_ROOT/claim.lock"
DYNAMIC_CLAIM_ROOT="$DYNAMIC_QUEUE_ROOT/worker_claims"
mkdir -p "$DYNAMIC_QUEUE_ROOT" "$DYNAMIC_CLAIM_ROOT"
python3 - "$MANIFEST" "$DYNAMIC_QUEUE_FILE" "$DYNAMIC_QUEUE_ROOT/queue_summary.json" "$DEFER_TASK_KEYS" <<'PY'
import csv
import json
import sys
from pathlib import Path

manifest = Path(sys.argv[1])
queue = Path(sys.argv[2])
summary_path = Path(sys.argv[3])
defer_task_keys = {key for key in sys.argv[4].split(",") if key}
queued = []
deferred = []
complete = 0
with manifest.open(newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        task_id = row["task_id"]
        expected = int(row["n_d_values"])
        summary = (
            Path(row["output_base"])
            / "dup_cache_only"
            / row["chrom"]
            / "task_outputs"
            / f"task_{task_id}"
            / "task_summary.json"
        )
        try:
            data = json.loads(summary.read_text())
            done = (
                int(data.get("failed_d_runs", 1) or 0) == 0
                and int(data.get("completed_d_runs", 0) or 0) == expected
            )
        except Exception:
            done = False
        if done:
            complete += 1
        else:
            task_key = f'{row["species"]}:{row["chrom"]}'
            if task_key in defer_task_keys:
                deferred.append(task_id)
            else:
                queued.append(task_id)

queued.extend(deferred)
queue.write_text("".join(f"{task_id}\n" for task_id in queued))
summary_path.write_text(json.dumps({
    "manifest": str(manifest),
    "complete_tasks_skipped": complete,
    "incomplete_tasks_queued": len(queued),
    "defer_task_keys": sorted(defer_task_keys),
    "deferred_tasks": len(deferred),
}, indent=2) + "\n")
print(
    f"dynamic_queue={queue} complete_skipped={complete} "
    f"queued={len(queued)} deferred={len(deferred)}"
)
PY
printf '0\n' > "$DYNAMIC_QUEUE_CURSOR"
: > "$DYNAMIC_QUEUE_LOCK"

queued_tasks=$(wc -l < "$DYNAMIC_QUEUE_FILE")
if (( queued_tasks == 0 )); then
  echo "All manifest tasks are already complete; no workers submitted."
  exit 0
fi

make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" clean
make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" \
  CC=/usr/bin/gcc CFLAGS=-O2 LDFLAGS=-lm dw_irf

submission="$OUTPUT_ROOT/submitted_worker_jobs.tsv"
printf "worker_id\tjob_id\twalltime\n" > "$submission"
job_ids=()
for worker_id in $(seq 0 $((N_WORKERS - 1))); do
  job_name=$(printf "dw_prim_w%02d" "$worker_id")
  exports="ALL,REPO_ROOT=$REPO_ROOT,TACC_SCRIPT_DIR=$TACC_SCRIPT_DIR,MANIFEST=$MANIFEST,WORKER_ID=$worker_id,N_WORKERS=$N_WORKERS,WORKER_MAX_SECONDS=$WORKER_MAX_SECONDS,AUTO_REQUEUE=$AUTO_REQUEUE,DYNAMIC_QUEUE_FILE=$DYNAMIC_QUEUE_FILE,DYNAMIC_QUEUE_CURSOR=$DYNAMIC_QUEUE_CURSOR,DYNAMIC_QUEUE_LOCK=$DYNAMIC_QUEUE_LOCK,DYNAMIC_CLAIM_ROOT=$DYNAMIC_CLAIM_ROOT,MODE=dup_cache_only,RUN_PARALLELISM=$RUN_PARALLELISM,RETRY_RUN_PARALLELISM=$RETRY_RUN_PARALLELISM,W=1200,INTERVAL_SIZE=1200,TUPLE_INDEX=3,MIN_REPORT_ARM=1000,TIMEOUT_SECONDS=$TIMEOUT_SECONDS,DW_IRF_ALLOW_TIMEOUTS=$DW_IRF_ALLOW_TIMEOUTS,BUILD_FIRST=0,DW_IRF_SCRATCH_ROOT=${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}},DW_IRF_RUN_GROUP=${DW_IRF_RUN_GROUP:-t2t_primate_dwirf_global_chunks_20260913},DW_IRF_RUN_ROOT=${DW_IRF_RUN_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/t2t_primate_dwirf_global_chunks_20260913},DW_IRF_MAX_CONCURRENT_D=$DW_IRF_MAX_CONCURRENT_D,DW_IRF_MIN_FREE_SCRATCH_GB=${DW_IRF_MIN_FREE_SCRATCH_GB:-200},DW_IRF_DRY_RUN=${DW_IRF_DRY_RUN:-0},DW_IRF_KEEP_BULKY_DIAGNOSTICS=${DW_IRF_KEEP_BULKY_DIAGNOSTICS:-0},DW_IRF_VERBOSE_SHARED_CACHE_AUDIT=${DW_IRF_VERBOSE_SHARED_CACHE_AUDIT:-0},DW_IRF_KEEP_RAW_STDOUT=${DW_IRF_KEEP_RAW_STDOUT:-0},DW_IRF_KEEP_ALIGNIN_CANDIDATES=${DW_IRF_KEEP_ALIGNIN_CANDIDATES:-0},DW_IRF_KEEP_ALIGNOUT_CALLS=${DW_IRF_KEEP_ALIGNOUT_CALLS:-0},$FILTER_EXPORTS"
  set +e
  out=$(sbatch \
    --account="$ACCOUNT" \
    --partition="$PARTITION" \
    --job-name="$job_name" \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task=56 \
    --mem=0 \
    --requeue \
    --time="$WALLTIME" \
    --output="$OUTPUT_ROOT/logs/slurm-worker-${worker_id}-%j.out" \
    --export="$exports" \
    "$SCRIPT_DIR/run_nonhuman_primate_global_worker.sh" 2>&1)
  submit_status=$?
  set -e
  echo "$out"
  if [[ "$submit_status" != "0" ]]; then
    echo "Worker submission stopped at worker $worker_id; the accepted workers will run and the chain controller will retry the remaining work." >&2
    break
  fi
  job_id=$(awk '/Submitted batch job/ {id=$NF} END {print id}' <<< "$out")
  if [[ -z "$job_id" ]]; then
    echo "Could not parse job id for worker $worker_id" >&2
    exit 3
  fi
  job_ids+=("$job_id")
  printf "%s\t%s\t%s\n" "$worker_id" "$job_id" "$WALLTIME" >> "$submission"
done

echo "worker_submission=$submission"

if [[ "${#job_ids[@]}" -eq 0 ]]; then
  echo "No worker jobs were accepted; not scheduling a chain controller." >&2
  exit 4
fi

if [[ "$AUTO_CHAIN" == "1" ]]; then
  if (( CHAIN_WAVE_INDEX >= CHAIN_MAX_WAVES )); then
    echo "auto_chain=enabled but CHAIN_WAVE_INDEX=$CHAIN_WAVE_INDEX reached CHAIN_MAX_WAVES=$CHAIN_MAX_WAVES; not scheduling another controller"
    exit 0
  fi

  dependency="afterany:$(IFS=:; echo "${job_ids[*]}")"
  next_wave=$((CHAIN_WAVE_INDEX + 1))
  chain_job_name=$(printf "dw_prim_chain%02d" "$next_wave")
  chain_exports="ALL,REPO_ROOT=$REPO_ROOT,TACC_SCRIPT_DIR=$TACC_SCRIPT_DIR,MANIFEST=$MANIFEST,NUCLEAR_TSV=$NUCLEAR_TSV,DATA_ROOT=$DATA_ROOT,OUTPUT_ROOT=$OUTPUT_ROOT,ACCOUNT=$ACCOUNT,PARTITION=$PARTITION,RUN_PARALLELISM=$RUN_PARALLELISM,RETRY_RUN_PARALLELISM=$RETRY_RUN_PARALLELISM,DW_IRF_MAX_CONCURRENT_D=$DW_IRF_MAX_CONCURRENT_D,N_WORKERS=$N_WORKERS,WORKER_MAX_SECONDS=$WORKER_MAX_SECONDS,NUM_BATCHES_PER_CHROM=$NUM_BATCHES_PER_CHROM,ARRAY_CHUNK_SIZE=$ARRAY_CHUNK_SIZE,D_STEP=$D_STEP,WALLTIME=$WALLTIME,TIMEOUT_SECONDS=$TIMEOUT_SECONDS,DW_IRF_ALLOW_TIMEOUTS=$DW_IRF_ALLOW_TIMEOUTS,SPECIES_FILTER=$SPECIES_FILTER,DEFER_TASK_KEYS=$DEFER_TASK_KEYS,FORCE_PREP=0,AUTO_CHAIN=1,CHAIN_WAVE_INDEX=$next_wave,CHAIN_MAX_WAVES=$CHAIN_MAX_WAVES,CHAIN_MAX_FAILED_TASKS=$CHAIN_MAX_FAILED_TASKS,DW_IRF_SCRATCH_ROOT=${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}},DW_IRF_RUN_GROUP=${DW_IRF_RUN_GROUP:-t2t_primate_dwirf_global_chunks_20260913},DW_IRF_RUN_ROOT=${DW_IRF_RUN_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/t2t_primate_dwirf_global_chunks_20260913},DW_IRF_MIN_FREE_SCRATCH_GB=${DW_IRF_MIN_FREE_SCRATCH_GB:-200},DW_IRF_DRY_RUN=${DW_IRF_DRY_RUN:-0},DW_IRF_KEEP_BULKY_DIAGNOSTICS=${DW_IRF_KEEP_BULKY_DIAGNOSTICS:-0},DW_IRF_VERBOSE_SHARED_CACHE_AUDIT=${DW_IRF_VERBOSE_SHARED_CACHE_AUDIT:-0},DW_IRF_KEEP_RAW_STDOUT=${DW_IRF_KEEP_RAW_STDOUT:-0},DW_IRF_KEEP_ALIGNIN_CANDIDATES=${DW_IRF_KEEP_ALIGNIN_CANDIDATES:-0},DW_IRF_KEEP_ALIGNOUT_CALLS=${DW_IRF_KEEP_ALIGNOUT_CALLS:-0},$FILTER_EXPORTS"
  out=$(sbatch \
    --account="$ACCOUNT" \
    --partition="$PARTITION" \
    --job-name="$chain_job_name" \
    --nodes=1 \
    --ntasks=1 \
    --cpus-per-task=56 \
    --mem=0 \
    --time=00:10:00 \
    --dependency="$dependency" \
    --output="$OUTPUT_ROOT/logs/slurm-chain-${next_wave}-%j.out" \
    --export="$chain_exports" \
    "$SCRIPT_DIR/chain_nonhuman_primate_global_workers.sh")
  echo "$out"
fi
