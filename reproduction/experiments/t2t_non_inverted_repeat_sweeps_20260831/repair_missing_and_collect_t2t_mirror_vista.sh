#!/usr/bin/env bash
# Repair the two failed T2T mirror-repeat manifest tasks, then collect compact
# chromosome summaries. Intended to run as a small Slurm job on TACC Vista.
#SBATCH --job-name=dw_mirror_repair_collect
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
export MODE=mirror
export REPEAT_TYPE=mirror
export OUTPUT_BASE="$root"
export CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$repo/data/t2t_hs1/chromosomes}"
export RUN_PARALLELISM=1
export W=1200
export INTERVAL_SIZE=1200
export TUPLE_INDEX=3
export MIN_REPORT_ARM=1000
export TIMEOUT_SECONDS=0
export BUILD_FIRST=0
export D_STEP=2000
export PYTHON="${PYTHON:-python3}"
export CHROMS="$chroms"
export DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER=1
export DW_IRF_DUPLICATE_CRITERIA_MODE=default
export DW_IRF_KEEP_TASK_INTERMEDIATES=0

source "$script_dir/tacc_safety.sh"
dwirf_init_scratch_policy
cd "$repo"

repair_root="$root/repair_missing_d_values"
mkdir -p "$repair_root/logs"
call_header=$'raw_call_id\tD\tW\tinterval_size\tchrom\tleft_start\tleft_end\tright_start\tright_end\tarm_len_left\tarm_len_right\tmin_arm_len\tmean_arm_len\tspacer_len\tidentity\tindel_pct\tscore\torientation\tsource_run\tsource_line_id'
status_header=$'D\truntime_seconds\texit_code\tparsed_call_count\thostname\ttask_id'

for task_id in 155 179; do
  batch=$(awk -F '\t' -v id="$task_id" 'NR > 1 && $1 == id {print $4; exit}' "$root/production_plan/global_task_manifest.tsv")
  if [[ -z "$batch" || ! -s "$batch" ]]; then
    echo "repair error: missing batch file for task $task_id" >&2
    exit 1
  fi

  orig_out="$root/mirror/chr1/task_outputs/task_$task_id"
  repair_out="$root/mirror/chr1/task_outputs/task_repair_$task_id"
  mkdir -p "$repair_out"
  printf '%s\n' "$call_header" > "$repair_out/parsed_calls.tsv"
  printf '%s\n' "$status_header" > "$repair_out/run_status.tsv"

  missing="$repair_root/task_${task_id}_missing_d_values.txt"
  awk 'NR == FNR {if (NR > 1) seen[$1] = 1; next} !($1 in seen) {print}' "$orig_out/run_status.tsv" "$batch" > "$missing"
  echo "repair_task=$task_id missing_count=$(wc -l < "$missing") missing_file=$missing"

  while read -r D; do
    [[ -z "$D" ]] && continue
    export CHROM=chr1
    export FASTA="$CHROM_FASTA_DIR/chr1.hs1.fa"
    export OUTPUT_ROOT="$repair_root/task_${task_id}"
    unset TASK_OUTPUT_DIR TASK_CALLS_TSV TASK_STATUS_TSV TASK_APPEND_LOCK

    set +e
    "$script_dir/run_one_d.sh" "$D" > "$repair_root/logs/task_${task_id}_D${D}.out" 2>&1
    rc=$?
    set -e

    run_dir="$OUTPUT_ROOT/runs/D${D}_W${W}"
    if [[ "$rc" != "0" ]]; then
      echo "repair run failed task=$task_id D=$D rc=$rc; see $repair_root/logs/task_${task_id}_D${D}.out" >&2
      exit "$rc"
    fi
    if [[ ! -s "$run_dir/parsed_calls.tsv" ]]; then
      echo "repair run missing parsed_calls.tsv task=$task_id D=$D" >&2
      exit 1
    fi

    awk 'NR > 1' "$run_dir/parsed_calls.tsv" >> "$repair_out/parsed_calls.tsv"
    parsed_count=$(( $(wc -l < "$run_dir/parsed_calls.tsv") - 1 ))
    if (( parsed_count < 0 )); then
      parsed_count=0
    fi
    runtime=$("$PYTHON" - "$run_dir/run_metadata.json" <<'PY'
import json
import sys

with open(sys.argv[1]) as handle:
    print(json.load(handle).get("runtime_seconds", 0))
PY
)
    host=$(hostname 2>/dev/null || echo unknown)
    printf '%s\t%s\t0\t%s\t%s\trepair_%s\n' "$D" "$runtime" "$parsed_count" "$host" "$task_id" >> "$repair_out/run_status.tsv"
  done < "$missing"

  cat > "$repair_out/task_summary.json" <<EOF
{
  "chrom": "chr1",
  "mode": "mirror",
  "task_id": "repair_$task_id",
  "source_failed_task_id": "$task_id",
  "missing_d_values_file": "$missing",
  "coordinate_output": "$repair_out/parsed_calls.tsv",
  "alignment_sequences_retained": false,
  "per_d_directories_retained": true,
  "repair_root": "$repair_root/task_${task_id}"
}
EOF
done

for CHROM in $chroms; do
  export CHROM
  export D_VALUES="$OUTPUT_BASE/$MODE/$CHROM/d_values_step${D_STEP}.txt"
  if [[ -s "$OUTPUT_BASE/$MODE/$CHROM/sweep_summary.json" ]]; then
    echo "collector_skip_existing $CHROM"
    continue
  fi
  echo "collector_start $CHROM $(date +%Y-%m-%dT%H:%M:%S%z)"
  "$TACC_SCRIPT_DIR/collect_chrom_sweep.sh"
  echo "collector_done $CHROM $(date +%Y-%m-%dT%H:%M:%S%z)"
done
