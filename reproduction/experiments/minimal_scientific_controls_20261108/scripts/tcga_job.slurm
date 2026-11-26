#!/bin/bash
#SBATCH -J ir-tcga-quality
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 02:00:00
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
controls_work=${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/minimal_scientific_controls_20261108
controls_python="${DWIRF_ANALYSIS_PYTHON:-python3}"
mkdir -p "$controls_work/bin"
g++ -O3 -std=c++17 "$controls_work/scripts/tcga_quality.cpp" -o "$controls_work/bin/tcga_quality"
"$controls_python" -B "$controls_work/scripts/run_tcga_sensitivity.py" --work "$controls_work"
