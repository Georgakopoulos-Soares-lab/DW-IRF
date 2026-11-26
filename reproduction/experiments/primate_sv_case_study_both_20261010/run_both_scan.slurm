#!/bin/bash
#SBATCH -J primate-case-both
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 64
#SBATCH -t 00:30:00
set -euo pipefail
root=${DWIRF_REPO_ROOT:-$PWD}
exp=$root/experiments/primate_sv_case_study_both_20261010
prior=$root/experiments/primate_sv_case_study_20261010
scratch=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/primate_sv_case_study_both_20261010
old_scratch=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/primate_sv_case_study_20261010
mkdir -p "$scratch"
ln -sfn "$old_scratch/tools" "$scratch/tools"
python3 "$exp/prepare_additional_queries.py" --root "$root" --exp "$exp" --scratch "$scratch"
pids=()
for sp in chimpanzee bonobo gorilla sumatran_orangutan bornean_orangutan siamang; do
 (
  "$old_scratch/tools/minimap2/minimap2" -t8 -xasm20 -c --cs=short -N20 -p0.5 "$old_scratch/$sp/genome.mmi" "$scratch/additional_queries.fa" > "$exp/$sp.additional_queries.paf"
  ln -sfn "$prior/$sp.human_queries.paf" "$exp/$sp.human_queries.paf"
  cat "$prior/$sp.extended_flanks.paf" "$exp/$sp.additional_queries.paf" > "$exp/$sp.extended_flanks.paf"
  python3 "$exp/compare_species.py" --exp "$exp" --scratch "$scratch" --species "$sp" --extended > "$exp/$sp.comparison.log"
 ) > "$exp/$sp.scan.log" 2>&1 &
 pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
test "$failed" -eq 0
echo "All six species completed"
