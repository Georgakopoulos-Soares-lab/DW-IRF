#!/usr/bin/env bash
# Collect the completed T2T mirror-repeat sweep outputs without rerunning the
# few D values that failed during task append. Compact outputs remain on scratch.
#SBATCH --job-name=dw_mirror_collect_skip
#SBATCH --partition=gh
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=56
#SBATCH --mem=0
#SBATCH --time=06:00:00

set -euo pipefail

root="${OUTPUT_BASE:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/t2t_mirror_repeat_full_genome_arm1k_20260831}"
repo="${REPO_ROOT:-${DWIRF_REPO_ROOT:-$PWD}}"
script_dir="${TACC_SCRIPT_DIR:-${DWIRF_SOFTWARE_ROOT:-$repo/..}/algorithms/DW-IRF/tacc}"
chroms="${CHROMS:-chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY}"

export REPO_ROOT="$repo"
export TACC_SCRIPT_DIR="$script_dir"
export DW_IRF_SCRATCH_ROOT="${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}}"
export DW_IRF_RUN_GROUP="${DW_IRF_RUN_GROUP:-experiments/t2t_mirror_repeat_full_genome_arm1k_20260831}"
export DW_IRF_RUN_ROOT="${DW_IRF_RUN_ROOT:-$root}"
export DW_IRF_COPY_COMPACT_TO_WORK=0
export DW_IRF_KEEP_BULKY_DIAGNOSTICS=0
export DW_IRF_VERBOSE_SHARED_CACHE_AUDIT=0
export DW_IRF_KEEP_RAW_STDOUT=0
export DW_IRF_KEEP_ALIGNIN_CANDIDATES=0
export DW_IRF_KEEP_ALIGNOUT_CALLS=0
export DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV=0
export DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV=0
export DW_IRF_LOG_TAIL_LINES=5000
export DW_IRF_MAX_LOG_MB=25
export DW_IRF_MIN_FREE_SCRATCH_GB="${DW_IRF_MIN_FREE_SCRATCH_GB:-200}"
export DW_IRF_MAX_CONCURRENT_D=1
export DW_IRF_KEEP_TASK_INTERMEDIATES=0
export MODE=mirror
export REPEAT_TYPE=mirror
export OUTPUT_BASE="$root"
export W=1200
export INTERVAL_SIZE=1200
export TUPLE_INDEX=3
export MIN_REPORT_ARM=1000
export D_STEP=2000
export PYTHON="${PYTHON:-python3}"
export CHROMS="$chroms"

source "$script_dir/tacc_safety.sh"
dwirf_init_scratch_policy
dwirf_assert_scratch_path "collector output base" "$root"
cd "$repo"

echo "collector_policy=skip_failed_missing_d_values"
echo "output_base=$root"

for CHROM in $chroms; do
  export CHROM
  export D_VALUES="$OUTPUT_BASE/$MODE/$CHROM/d_values_step${D_STEP}.txt"
  if [[ -s "$OUTPUT_BASE/$MODE/$CHROM/sweep_summary.json" ]]; then
    echo "collector_skip_existing $CHROM"
    continue
  fi
  if [[ ! -d "$OUTPUT_BASE/$MODE/$CHROM/task_outputs" ]]; then
    echo "collector_missing_task_outputs $CHROM" >&2
    exit 1
  fi
  echo "collector_start $CHROM $(date +%Y-%m-%dT%H:%M:%S%z)"
  "$TACC_SCRIPT_DIR/collect_chrom_sweep.sh"
  echo "collector_done $CHROM $(date +%Y-%m-%dT%H:%M:%S%z)"
done

"$PYTHON" - "$root" $chroms <<'PY'
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
chroms = sys.argv[2:]
rows = []
for chrom in chroms:
    summary_path = root / "mirror" / chrom / "sweep_summary.json"
    collection_path = root / "mirror" / chrom / "task_collection_summary.json"
    row = {"chrom": chrom, "sweep_summary": str(summary_path), "has_sweep_summary": summary_path.exists()}
    if collection_path.exists():
        with collection_path.open() as handle:
            row.update({f"task_collection_{k}": v for k, v in json.load(handle).items()})
    rows.append(row)

out = root / "mirror" / "collector_skip_failed_manifest_summary.tsv"
keys = []
seen = set()
for row in rows:
    for key in row:
        if key not in seen:
            keys.append(key)
            seen.add(key)
with out.open("w") as handle:
    handle.write("\t".join(keys) + "\n")
    for row in rows:
        handle.write("\t".join(str(row.get(k, "")) for k in keys) + "\n")
print(f"wrote {out}")
PY
