#!/bin/bash
#SBATCH -J ir-primate-summary
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 02:00:00
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
controls_work=${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/minimal_scientific_controls_20261108
mkdir -p "$controls_work/bin"
g++ -O3 -std=c++17 "$controls_work/scripts/catalogue_distributions.cpp" -o "$controls_work/bin/catalogue_distributions"
python3 -B "$controls_work/scripts/run_primate_summaries.py" --work "$controls_work"
