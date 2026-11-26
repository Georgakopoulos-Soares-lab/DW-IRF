#!/bin/bash
#SBATCH -p gg,gh-dev
#SBATCH -N1
#SBATCH -n1
#SBATCH -c8
#SBATCH -t 00:45:00
set -euo pipefail
cd "${DWIRF_SCRATCH_ROOT:?Set DWIRF_SCRATCH_ROOT}/experiments/phylop_evolutionary_depth_20261115"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD/runtime"
py="${PHYLOP_PYTHON:-python3}"
for n in primate17 mammal241 vertebrate100; do test -s "inputs/$n.verified.tsv"; done
"$py" scripts/test_score.py
"$py" scripts/score.py --chrom chr22
"$py" scripts/check_chr22.py
printf '%s\n' chr{1..21} chrX chrY | xargs -P 6 -I '{}' "$py" scripts/score.py --chrom '{}'
