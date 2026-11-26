#!/bin/bash
#SBATCH -p gg,gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 00:25:00
set -eu
cd "${DWIRF_SCRATCH_ROOT:?Set DWIRF_SCRATCH_ROOT}/experiments/primate_ir_architecture_orthology_20261114"
ORTH_MODE=original python3 scripts/pilot.py 5
python3 scripts/pilot.py 5
python3 - <<'PY'
import csv
r=list(csv.DictReader(open('debug_controls/independent.architecture_classifications.tsv'),delimiter='\t'))
c=[x for x in r if x['locus']=='C034'];print(c,flush=True)
assert any(x['species']=='human' and x['state'].startswith('INVERTED') for x in c)
assert sum(x['species']!='human' and x['state'].startswith('INVERTED') for x in c)>=1
PY
python3 scripts/pilot.py 15
