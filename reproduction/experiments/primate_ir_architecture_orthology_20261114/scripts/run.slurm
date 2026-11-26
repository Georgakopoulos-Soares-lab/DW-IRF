#!/bin/bash
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 01:30:00
set -euo pipefail
cd "${DWIRF_SCRATCH_ROOT:?Set DWIRF_SCRATCH_ROOT}/experiments/primate_ir_architecture_orthology_20261114"
python3 scripts/pilot.py 15
python3 scripts/validate_pilot.py
python3 scripts/pilot.py 200
