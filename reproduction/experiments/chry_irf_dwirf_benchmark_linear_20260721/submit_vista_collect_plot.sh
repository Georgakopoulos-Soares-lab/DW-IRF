#!/usr/bin/env bash
#SBATCH -J chry_bench_plot
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 01:00:00

set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/chry_irf_dwirf_benchmark_linear_20260721"
WORK_OUT="${WORK_OUT:-${DWIRF_WORK_ROOT:-$PWD/results}/chry_irf_dwirf_benchmark_linear_20260721}"

mkdir -p "$EXP/logs" "$WORK_OUT"
cd "$REPO"

python3 "$EXP/run_benchmark.py" --mode collect
python3 "$EXP/plot_benchmark.py" --exp-dir "$EXP"

rsync -a \
  --exclude='*.dat' --exclude='*.dat.gz' --exclude='*.stdout.txt' --exclude='*.stdout.txt.gz' \
  --exclude='parsed_calls.tsv' --exclude='dw_irf_alignout_calls*.tsv' --exclude='dw_irf_alignin_candidates.tsv' \
  "$EXP/" "$WORK_OUT/"

echo "finished=$(date -Is)"
