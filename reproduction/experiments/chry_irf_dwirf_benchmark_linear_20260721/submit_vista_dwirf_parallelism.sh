#!/usr/bin/env bash
#SBATCH -J chry_dwirf_scaling
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 48:00:00

set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/chry_irf_dwirf_benchmark_linear_20260721"
WORK_OUT="${WORK_OUT:-${DWIRF_WORK_ROOT:-$PWD/results}/chry_irf_dwirf_benchmark_linear_20260721}"
PARALLELISM_LOOKBACK="${PARALLELISM_LOOKBACK:-200000}"
PARALLELISMS="${PARALLELISMS:-1,2,4,8}"
DWIRF_TIMEOUT_SECONDS="${DWIRF_TIMEOUT_SECONDS:-172800}"
MEMORY_MB="${MEMORY_MB:-32768}"

mkdir -p "$EXP/logs" "$WORK_OUT"
cd "$REPO"

copy_compact_results() {
  rsync -a \
    --exclude='*.dat' --exclude='*.dat.gz' --exclude='*.stdout.txt' --exclude='*.stdout.txt.gz' \
    --exclude='parsed_calls.tsv' --exclude='dw_irf_alignout_calls*.tsv' --exclude='dw_irf_alignin_candidates.tsv' \
    "$EXP/" "$WORK_OUT/"
}
trap copy_compact_results EXIT

{
  echo "job_id=${SLURM_JOB_ID:-NA}"
  echo "host=$(hostname)"
  echo "started=$(date -Is)"
  echo "parallelism_lookback=$PARALLELISM_LOOKBACK"
  echo "parallelisms=$PARALLELISMS"
  echo "dwirf_timeout_seconds=$DWIRF_TIMEOUT_SECONDS"
  echo "memory_mb=$MEMORY_MB"
  python3 --version
} > "$EXP/logs/job_environment_parallelism_${SLURM_JOB_ID:-manual}.txt"

test -s "$REPO/data/t2t_hs1/chrY.hs1.fa"
make -C "${DWIRF_SOFTWARE_ROOT:-$REPO/..}/algorithms/DW-IRF/full_source" dw_irf
test -x "${DWIRF_SOFTWARE_ROOT:-$REPO/..}/algorithms/DW-IRF/full_source/dw_irf"

python3 "$EXP/run_benchmark.py" \
  --mode parallelism \
  --max-lookbacks "$PARALLELISM_LOOKBACK" \
  --parallelisms "$PARALLELISMS" \
  --dwirf-timeout-seconds "$DWIRF_TIMEOUT_SECONDS" \
  --memory-mb "$MEMORY_MB" \
  --resume

copy_compact_results
trap - EXIT
echo "finished=$(date -Is)"
