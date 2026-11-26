#!/bin/bash
#SBATCH --job-name=ir_phylop17
#SBATCH --partition=gh-dev
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:24:00
set -euo pipefail
export TACC_SYSTEM=vista
: "${PHYLOP_WORK_DIR:?Set PHYLOP_WORK_DIR to an external scratch directory}"
export PHYLOP_WORK_DIR
export PHYLOP_PYTHON="$PHYLOP_WORK_DIR/python_env/bin/python"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MPLCONFIGDIR="$PHYLOP_WORK_DIR/matplotlib"
export XDG_CACHE_HOME="$PHYLOP_WORK_DIR/cache"
export PIP_CACHE_DIR="$PHYLOP_WORK_DIR/pip_cache"
export CC=/usr/bin/gcc
export CXX=/usr/bin/g++
REPO="${DWIRF_REPO_ROOT:?Set DWIRF_REPO_ROOT to the reproduction directory}"
mkdir -p "$PHYLOP_WORK_DIR/logs"
if [[ ! -x "$PHYLOP_PYTHON" ]]; then python3 -m venv "$PHYLOP_WORK_DIR/python_env"; fi
"$PHYLOP_PYTHON" -m pip install numpy==1.26.4 pandas==2.2.3 scipy==1.13.1 matplotlib==3.9.4 pyBigWig==0.3.24
cd "$REPO"
bash experiments/phylop_conservation/scripts/run.sh
