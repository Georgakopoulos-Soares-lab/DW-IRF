#!/bin/bash
#SBATCH -J paper-ci-bootstrap
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 00:30:00
set -euo pipefail
export OPENBLAS_NUM_THREADS=16 OMP_NUM_THREADS=16
exp=${DWIRF_WORK_ROOT:-$PWD/results}/paper_intervals_20261017
python3 "$exp/scripts/bootstrap_tcga.py" --exp "$exp" --replicates 5000
