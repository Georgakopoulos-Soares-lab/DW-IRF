#!/bin/bash
#SBATCH --job-name=mirror_complete5
#SBATCH --partition=gh-dev,gh
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:10:00
set -euo pipefail
repo=${DWIRF_REPO_ROOT:-$PWD}
root=${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/t2t_mirror_repeat_full_genome_arm1k_20260831
repair=$root/repair_missing_d_values
mkdir -p "$repair/logs" "$repair/cache"
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$repair/cache" XDG_CACHE_HOME="$repair/cache"
export REPO_ROOT="$repo" TACC_SCRIPT_DIR="${DWIRF_SOFTWARE_ROOT:-$repo/..}/algorithms/DW-IRF/tacc"
export DW_IRF_SCRATCH_ROOT=${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}
export DW_IRF_RUN_GROUP=experiments/t2t_mirror_repeat_full_genome_arm1k_20260831
export DW_IRF_RUN_ROOT="$root" DW_IRF_COPY_COMPACT_TO_WORK=0
export DW_IRF_KEEP_BULKY_DIAGNOSTICS=0 DW_IRF_KEEP_RAW_STDOUT=0
export DW_IRF_KEEP_ALIGNIN_CANDIDATES=0 DW_IRF_KEEP_ALIGNOUT_CALLS=0
export DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV=0 DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV=0
export DW_IRF_VERBOSE_SHARED_CACHE_AUDIT=0 DW_IRF_KEEP_TASK_INTERMEDIATES=1
export DW_IRF_LOG_TAIL_LINES=5000 DW_IRF_MAX_LOG_MB=25 DW_IRF_MIN_FREE_SCRATCH_GB=200
export DW_IRF_MAX_CONCURRENT_D=1 RUN_PARALLELISM=1
export DW_IRF_SHARED_IR_CACHE_MODE=shared DW_IRF_USE_SHARED_MMAP=1
export DW_IRF_SHARED_IR_CACHE_MMAP_PATH="$repair/cache/mirror_chr1.mmap"
export DW_IRF_KEEP_MMAP=1 DW_IRF_KEEP_FAILED_MMAP=1
export DW_IRF_CAP_INWARD_ALIGNMENT=0 DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS=1
export DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS=1200 DW_IRF_DUP_REJECTION_CACHE_RADIUS=1200
export DW_IRF_POST_ALIGNOUT_CONTAINMENT=1 DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER=1
export DW_IRF_DUPLICATE_CRITERIA_MODE=default
export CHROM=chr1 FASTA="$repo/data/t2t_hs1/chromosomes/chr1.hs1.fa"
export REPEAT_TYPE=mirror MODE=mirror W=1200 INTERVAL_SIZE=1200 TUPLE_INDEX=3
export MIN_REPORT_ARM=1000 TIMEOUT_SECONDS=0 BUILD_FIRST=0 PYTHON=python3
unset TASK_OUTPUT_DIR TASK_CALLS_TSV TASK_STATUS_TSV TASK_APPEND_LOCK
cd "$repo"
for D in 59540000 59546000 59554000 59576000 68802000; do
    if (( D < 60000000 )); then task=155; else task=179; fi
    export OUTPUT_ROOT="$repair/task_$task"
    export RUN_MARKER_ROOT="$OUTPUT_ROOT/run_markers"
    "$TACC_SCRIPT_DIR/run_one_d.sh" "$D" > "$repair/logs/D${D}.out" 2>&1
done
python3 "$repair/recollect.py"
# Remove only the newly created cache after successful publication/certification.
rm -f "$repair/cache/mirror_chr1.mmap"
