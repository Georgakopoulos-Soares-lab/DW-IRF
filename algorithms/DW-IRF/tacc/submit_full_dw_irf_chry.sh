#!/usr/bin/env bash
set -euo pipefail

LOCAL_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$LOCAL_SCRIPT_DIR/../../.." && pwd)}"
SCRIPT_DIR="$REPO_ROOT/algorithms/DW-IRF/tacc"
source "$SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy
FASTA="${FASTA:-$REPO_ROOT/data/t2t_hs1/chrY.hs1.fa}"
OUTPUT_ROOT="${OUTPUT_ROOT:-$DW_IRF_RUN_ROOT/chry_arm1k_d_sweep/full_sweep}"
D_STEP="${D_STEP:-2000}"
D_VALUES="${D_VALUES:-$OUTPUT_ROOT/d_values_step${D_STEP}.txt}"
BATCH_DIR="${BATCH_DIR:-$OUTPUT_ROOT/d_batches_step${D_STEP}}"
NUM_BATCHES="${NUM_BATCHES:-256}"
MAX_CONCURRENT_BATCHES="${MAX_CONCURRENT_BATCHES:-4}"
W="${W:-1200}"
INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${TUPLE_INDEX:-3}"
PYTHON="${PYTHON:-python3}"
ACCOUNT="${ACCOUNT:-}"
PARTITION="${PARTITION:-normal}"
WALLTIME="${WALLTIME:-12:00:00}"
CALIBRATION_SUMMARY="${CALIBRATION_SUMMARY:-$REPO_ROOT/experiments/chry_arm1k_d_sweep/runtime_calibration/runtime_calibration_summary.tsv}"
FORCE_WITHOUT_CALIBRATION=0

if [[ "${1:-}" == "--force-without-calibration" ]]; then
  FORCE_WITHOUT_CALIBRATION=1
  shift
fi

if [[ "${1:-}" != "--worker" ]]; then
  if [[ ! -s "$CALIBRATION_SUMMARY" && "$FORCE_WITHOUT_CALIBRATION" != "1" ]]; then
    echo "Refusing to submit full sweep: missing runtime calibration summary: $CALIBRATION_SUMMARY" >&2
    echo "Run submit_runtime_calibration_dw_irf_chry.sh first, or pass --force-without-calibration." >&2
    exit 2
  fi
  mkdir -p "$OUTPUT_ROOT" "$(dirname "$D_VALUES")" "$BATCH_DIR"
  dwirf_assert_scratch_path "OUTPUT_ROOT" "$OUTPUT_ROOT"
  dwirf_check_scratch_space "$OUTPUT_ROOT"
  dwirf_write_env_snapshot "$OUTPUT_ROOT/submission_environment_snapshot.txt"
  if [[ ! -s "$D_VALUES" ]]; then
    "$PYTHON" "$SCRIPT_DIR/generate_d_values.py" --fasta "$FASTA" --out "$D_VALUES" --out-dir "$(dirname "$D_VALUES")" --d-step "$D_STEP" --write-test-values >/dev/null
  fi
  "$PYTHON" "$SCRIPT_DIR/make_d_batches.py" --d-values "$D_VALUES" --out-dir "$BATCH_DIR" --num-batches "$NUM_BATCHES"
  last=$((NUM_BATCHES - 1))
  sbatch_args=(--job-name=dw_irf_chry_full --nodes=1 --ntasks=1 --cpus-per-task="${CPUS_PER_TASK:-56}" --mem="${MEMORY:-0}" --time="$WALLTIME" --partition="$PARTITION" --array="0-${last}%${MAX_CONCURRENT_BATCHES}" --output="$OUTPUT_ROOT/slurm-full-%A_%a.out" --export=ALL,REPO_ROOT="$REPO_ROOT",FASTA="$FASTA",OUTPUT_ROOT="$OUTPUT_ROOT",D_VALUES="$D_VALUES",BATCH_DIR="$BATCH_DIR",W="$W",INTERVAL_SIZE="$INTERVAL_SIZE",TUPLE_INDEX="$TUPLE_INDEX",PYTHON="$PYTHON",RUN_PARALLELISM="${RUN_PARALLELISM:-}",DW_IRF_SCRATCH_ROOT="$DW_IRF_SCRATCH_ROOT",DW_IRF_RUN_GROUP="$DW_IRF_RUN_GROUP",DW_IRF_RUN_ROOT="$DW_IRF_RUN_ROOT",DW_IRF_MAX_CONCURRENT_D="$DW_IRF_MAX_CONCURRENT_D",DW_IRF_MIN_FREE_SCRATCH_GB="$DW_IRF_MIN_FREE_SCRATCH_GB",DW_IRF_DRY_RUN="${DW_IRF_DRY_RUN:-0}" "$0" --worker)
  if [[ -n "$ACCOUNT" ]]; then sbatch_args=(--account="$ACCOUNT" "${sbatch_args[@]}"); fi
  echo "Full-sweep D values: $D_VALUES"
  echo "Batch directory: $BATCH_DIR"
  echo "Submitting: sbatch ${sbatch_args[*]}"
  exec sbatch "${sbatch_args[@]}"
fi

cd "$REPO_ROOT"
make -C algorithms/DW-IRF/full_source dw_irf
mkdir -p "$OUTPUT_ROOT/runs" "$OUTPUT_ROOT/tables" "$OUTPUT_ROOT/logs"
dwirf_assert_scratch_path "OUTPUT_ROOT" "$OUTPUT_ROOT"
dwirf_check_scratch_space "$OUTPUT_ROOT"
batch_file="$BATCH_DIR/batch_$(printf '%03d' "${SLURM_ARRAY_TASK_ID:-0}").txt"
if [[ ! -s "$batch_file" ]]; then
  echo "Missing or empty batch file: $batch_file" >&2
  exit 2
fi
parallelism="${RUN_PARALLELISM:-$DW_IRF_MAX_CONCURRENT_D}"
if [[ "$parallelism" -gt "$DW_IRF_MAX_CONCURRENT_D" ]]; then parallelism="$DW_IRF_MAX_CONCURRENT_D"; fi
export REPO_ROOT FASTA OUTPUT_ROOT W INTERVAL_SIZE TUPLE_INDEX PYTHON BUILD_FIRST=0
xargs -n 1 -P "$parallelism" "$SCRIPT_DIR/run_one_d.sh" < "$batch_file"
