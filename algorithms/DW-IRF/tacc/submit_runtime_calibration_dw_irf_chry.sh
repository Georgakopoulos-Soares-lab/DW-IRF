#!/usr/bin/env bash
set -euo pipefail

LOCAL_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$LOCAL_SCRIPT_DIR/../../.." && pwd)}"
SCRIPT_DIR="$REPO_ROOT/algorithms/DW-IRF/tacc"
source "$SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy
FASTA="${FASTA:-$REPO_ROOT/data/t2t_hs1/chrY.hs1.fa}"
OUTPUT_ROOT="${OUTPUT_ROOT:-$DW_IRF_RUN_ROOT/chry_arm1k_d_sweep/runtime_calibration}"
FULL_D_VALUES="${FULL_D_VALUES:-$OUTPUT_ROOT/d_values_step${D_STEP:-2000}.txt}"
D_VALUES="${D_VALUES:-$OUTPUT_ROOT/runtime_calibration_d_values.txt}"
D_STEP="${D_STEP:-2000}"
NUM_SAMPLES="${NUM_SAMPLES:-200}"
W="${W:-1200}"
INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${TUPLE_INDEX:-3}"
PYTHON="${PYTHON:-python3}"
ACCOUNT="${ACCOUNT:-}"
PARTITION="${PARTITION:-normal}"
WALLTIME="${WALLTIME:-00:30:00}"

if [[ "${1:-}" != "--worker" ]]; then
  mkdir -p "$OUTPUT_ROOT" "$(dirname "$FULL_D_VALUES")"
  dwirf_assert_scratch_path "OUTPUT_ROOT" "$OUTPUT_ROOT"
  dwirf_check_scratch_space "$OUTPUT_ROOT"
  dwirf_write_env_snapshot "$OUTPUT_ROOT/submission_environment_snapshot.txt"
  if [[ ! -s "$FULL_D_VALUES" ]]; then
    "$PYTHON" "$SCRIPT_DIR/generate_d_values.py" --fasta "$FASTA" --out "$FULL_D_VALUES" --out-dir "$(dirname "$FULL_D_VALUES")" --d-step "$D_STEP" --write-test-values >/dev/null
  fi
  "$PYTHON" "$SCRIPT_DIR/generate_runtime_calibration_ds.py" --fasta "$FASTA" --out "$D_VALUES" --num-samples "$NUM_SAMPLES" --d-step-grid "$D_STEP"
  sbatch_args=(--job-name=dw_irf_chry_cal --nodes=1 --ntasks=1 --cpus-per-task="${CPUS_PER_TASK:-56}" --mem="${MEMORY:-0}" --time="$WALLTIME" --partition="$PARTITION" --output="$OUTPUT_ROOT/slurm-cal-%j.out" --export=ALL,REPO_ROOT="$REPO_ROOT",FASTA="$FASTA",OUTPUT_ROOT="$OUTPUT_ROOT",D_VALUES="$D_VALUES",FULL_D_VALUES="$FULL_D_VALUES",W="$W",INTERVAL_SIZE="$INTERVAL_SIZE",TUPLE_INDEX="$TUPLE_INDEX",PYTHON="$PYTHON",RUN_PARALLELISM="${RUN_PARALLELISM:-}",DW_IRF_SCRATCH_ROOT="$DW_IRF_SCRATCH_ROOT",DW_IRF_RUN_GROUP="$DW_IRF_RUN_GROUP",DW_IRF_RUN_ROOT="$DW_IRF_RUN_ROOT",DW_IRF_MAX_CONCURRENT_D="$DW_IRF_MAX_CONCURRENT_D",DW_IRF_MIN_FREE_SCRATCH_GB="$DW_IRF_MIN_FREE_SCRATCH_GB",DW_IRF_DRY_RUN="${DW_IRF_DRY_RUN:-0}" "$0" --worker)
  if [[ -n "$ACCOUNT" ]]; then sbatch_args=(--account="$ACCOUNT" "${sbatch_args[@]}"); fi
  echo "Runtime-calibration D values: $D_VALUES"
  echo "Submitting: sbatch ${sbatch_args[*]}"
  exec sbatch "${sbatch_args[@]}"
fi

cd "$REPO_ROOT"
make -C algorithms/DW-IRF/full_source dw_irf
mkdir -p "$OUTPUT_ROOT/runs" "$OUTPUT_ROOT/tables" "$OUTPUT_ROOT/logs"
dwirf_assert_scratch_path "OUTPUT_ROOT" "$OUTPUT_ROOT"
dwirf_check_scratch_space "$OUTPUT_ROOT"
parallelism="${RUN_PARALLELISM:-$DW_IRF_MAX_CONCURRENT_D}"
if [[ "$parallelism" -gt "$DW_IRF_MAX_CONCURRENT_D" ]]; then parallelism="$DW_IRF_MAX_CONCURRENT_D"; fi
export REPO_ROOT FASTA OUTPUT_ROOT W INTERVAL_SIZE TUPLE_INDEX PYTHON BUILD_FIRST=0
xargs -n 1 -P "$parallelism" "$SCRIPT_DIR/run_one_d.sh" < "$D_VALUES"
"$PYTHON" "$SCRIPT_DIR/collect_dw_irf_sweep.py" --runs-root "$OUTPUT_ROOT/runs" --results-dir "$OUTPUT_ROOT" --d-values "$D_VALUES" --full-d-values "$FULL_D_VALUES" --runtime-calibration --cores-per-node "$parallelism" --max-concurrent-batches "${MAX_CONCURRENT_BATCHES:-4}" --min-arm-len 1000 --containment-tolerance-bp 0
"$PYTHON" "$SCRIPT_DIR/validate_sweep_outputs.py" --requested-d-values "$D_VALUES" --runs-root "$OUTPUT_ROOT/runs" --results-dir "$OUTPUT_ROOT" --w "$W" --min-arm-len 1000 --containment-tolerance-bp 0
