#!/bin/bash
#SBATCH -J primate-both-validate
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 48
#SBATCH -t 00:20:00
set -euo pipefail
exp=${DWIRF_REPO_ROOT:-$PWD}/experiments/primate_sv_case_study_both_20261010
scratch=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/primate_sv_case_study_both_20261010
pids=()
for sp in chimpanzee bonobo gorilla sumatran_orangutan bornean_orangutan siamang; do
 (
  python3 "$exp/compare_species.py" --exp "$exp" --scratch "$scratch" --species "$sp" --extended > "$exp/$sp.comparison.log"
  python3 "$exp/validate_locus_architecture.py" --exp "$exp" --scratch "$scratch" --species "$sp" --targets "$exp/validation_targets.txt" --timeout 30 > "$exp/$sp.validation.log"
 ) > "$exp/$sp.final.log" 2>&1 &
 pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
test "$failed" -eq 0
echo "All final comparisons and targeted validations completed"
