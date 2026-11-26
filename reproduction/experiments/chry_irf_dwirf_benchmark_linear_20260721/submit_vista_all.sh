#!/usr/bin/env bash
set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/chry_irf_dwirf_benchmark_linear_20260721"
LOOKBACKS="${LOOKBACKS:-50000 100000 150000 200000 250000 300000 350000 400000}"
ARRAY_CONCURRENCY_IRF="${ARRAY_CONCURRENCY_IRF:-2}"
ARRAY_CONCURRENCY_DWIRF="${ARRAY_CONCURRENCY_DWIRF:-1}"

cd "$REPO"
mkdir -p "$EXP/logs"

values=()
for lookback in ${LOOKBACKS//,/ }; do
  values+=("$lookback")
done
last_index=$((${#values[@]} - 1))

irf_out=$(sbatch --array="0-${last_index}%${ARRAY_CONCURRENCY_IRF}" --export=ALL,REPO="$REPO",LOOKBACKS="$LOOKBACKS" "$EXP/submit_vista_linear_irf_array.sh")
dwirf_out=$(sbatch --array="0-${last_index}%${ARRAY_CONCURRENCY_DWIRF}" --export=ALL,REPO="$REPO",LOOKBACKS="$LOOKBACKS" "$EXP/submit_vista_linear_dwirf8_array.sh")
par_out=$(sbatch --export=ALL,REPO="$REPO" "$EXP/submit_vista_dwirf_parallelism.sh")

irf_id=$(awk '/Submitted batch job/ {print $4; exit}' <<< "$irf_out")
dwirf_id=$(awk '/Submitted batch job/ {print $4; exit}' <<< "$dwirf_out")
par_id=$(awk '/Submitted batch job/ {print $4; exit}' <<< "$par_out")

collect_out=$(sbatch --dependency="afterany:${irf_id}:${dwirf_id}:${par_id}" --export=ALL,REPO="$REPO" "$EXP/submit_vista_collect_plot.sh")

{
  echo "$irf_out"
  echo "$dwirf_out"
  echo "$par_out"
  echo "$collect_out"
  echo "IRF_ARRAY_JOB=$irf_id"
  echo "DWIRF8_ARRAY_JOB=$dwirf_id"
  echo "PARALLELISM_JOB=$par_id"
  echo "COLLECT_JOB=$(awk '/Submitted batch job/ {print $4; exit}' <<< "$collect_out")"
} | tee "$EXP/logs/submitted_jobs_$(date +%Y%m%d_%H%M%S).txt"
