#!/usr/bin/env bash
#SBATCH -J chry_dwirf8_linear
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 48:00:00

set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/chry_irf_dwirf_benchmark_linear_20260721"
WORK_OUT="${WORK_OUT:-${DWIRF_WORK_ROOT:-$PWD/results}/chry_irf_dwirf_benchmark_linear_20260721}"
LOOKBACKS="${LOOKBACKS:-50000 100000 150000 200000 250000 300000 350000 400000}"
DWIRF_TIMEOUT_SECONDS="${DWIRF_TIMEOUT_SECONDS:-172800}"
MEMORY_MB="${MEMORY_MB:-32768}"

mkdir -p "$EXP/logs" "$WORK_OUT"
cd "$REPO"

values=()
for lookback in ${LOOKBACKS//,/ }; do
  values+=("$lookback")
done
idx="${SLURM_ARRAY_TASK_ID:-0}"
LOOKBACK="${values[$idx]:?bad SLURM_ARRAY_TASK_ID=$idx for LOOKBACKS=$LOOKBACKS}"

copy_compact_results() {
  rsync -a \
    --exclude='*.dat' --exclude='*.dat.gz' --exclude='*.stdout.txt' --exclude='*.stdout.txt.gz' \
    --exclude='parsed_calls.tsv' --exclude='dw_irf_alignout_calls*.tsv' --exclude='dw_irf_alignin_candidates.tsv' \
    "$EXP/" "$WORK_OUT/"
}
trap copy_compact_results EXIT

{
  echo "job_id=${SLURM_JOB_ID:-NA}"
  echo "array_task=${SLURM_ARRAY_TASK_ID:-NA}"
  echo "host=$(hostname)"
  echo "started=$(date -Is)"
  echo "lookback=$LOOKBACK"
  echo "dwirf_timeout_seconds=$DWIRF_TIMEOUT_SECONDS"
  echo "memory_mb=$MEMORY_MB"
  python3 --version
} > "$EXP/logs/job_environment_dwirf8_${SLURM_JOB_ID:-manual}_${idx}.txt"

test -s "$REPO/data/t2t_hs1/chrY.hs1.fa"
make -C "${DWIRF_SOFTWARE_ROOT:-$REPO/..}/algorithms/DW-IRF/full_source" dw_irf
test -x "${DWIRF_SOFTWARE_ROOT:-$REPO/..}/algorithms/DW-IRF/full_source/dw_irf"

python3 "$EXP/run_benchmark.py" \
  --mode linear \
  --max-lookbacks "$LOOKBACK" \
  --skip-irf \
  --dwirf-linear-parallelism 8 \
  --dwirf-timeout-seconds "$DWIRF_TIMEOUT_SECONDS" \
  --memory-mb "$MEMORY_MB" \
  --resume

copy_compact_results
trap - EXIT
echo "finished=$(date -Is)"
