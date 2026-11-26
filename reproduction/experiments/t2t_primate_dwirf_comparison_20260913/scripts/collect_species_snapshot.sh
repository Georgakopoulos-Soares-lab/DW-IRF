#!/usr/bin/env bash
set -euo pipefail

SPECIES="${SPECIES:?SPECIES is required}"
REPO_ROOT="${REPO_ROOT:-${DWIRF_REPO_ROOT:-$PWD}}"
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:-${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/tacc}"
EXP_DIR="${EXP_DIR:-${DWIRF_REPO_ROOT:-$PWD}/experiments/t2t_primate_dwirf_comparison_20260913}"
OUTPUT_ROOT="${OUTPUT_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/t2t_primate_dwirf_comparison_20260913_global_chunks}"
NUCLEAR_TSV="${NUCLEAR_TSV:-$EXP_DIR/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"
MANIFEST="${MANIFEST:-$OUTPUT_ROOT/production_plan/global_task_manifest.tsv}"
WORK_RESULTS_ROOT="${WORK_RESULTS_ROOT:-$EXP_DIR/compact_results/$SPECIES}"
EXCLUDE_TASK_IDS="${EXCLUDE_TASK_IDS:-}"
COLLECT_MAX_SECONDS="${COLLECT_MAX_SECONDS:-3300}"
COLLECT_CHROMS_PER_RUN="${COLLECT_CHROMS_PER_RUN:-1}"
COLLECT_PARALLELISM="${COLLECT_PARALLELISM:-1}"
AUTO_REQUEUE="${AUTO_REQUEUE:-0}"
PYTHON="${PYTHON:-python3}"
MODE=dup_cache_only
START_EPOCH=$(date +%s)
COLLECTED_THIS_RUN=0
requeue_watchdog_pid=""
requeue_marker="${TMPDIR:-/tmp}/dwirf_snapshot_requeue_${SLURM_JOB_ID:-manual}"

mkdir -p "$WORK_RESULTS_ROOT/$MODE"

mapfile -t species_chroms < <(awk -F '\t' -v species="$SPECIES" '
  NR > 1 && $1 == species {print $4}
' "$NUCLEAR_TSV")
if (( ${#species_chroms[@]} == 0 )); then
  echo "no nuclear chromosomes found for $SPECIES" >&2
  exit 2
fi

request_requeue() {
  if [[ "$AUTO_REQUEUE" == "1" && -n "${SLURM_JOB_ID:-}" ]]; then
    if mkdir "$requeue_marker" 2>/dev/null; then
      echo "requeueing snapshot collector $SLURM_JOB_ID"
      scontrol requeue "$SLURM_JOB_ID"
    fi
  fi
}

cleanup_requeue_watchdog() {
  if [[ -n "$requeue_watchdog_pid" ]]; then
    kill "$requeue_watchdog_pid" 2>/dev/null || true
  fi
}

if [[ "$AUTO_REQUEUE" == "1" && -n "${SLURM_JOB_ID:-}" ]]; then
  rm -rf "$requeue_marker"
  (
    sleep "$COLLECT_MAX_SECONDS"
    request_requeue
  ) &
  requeue_watchdog_pid=$!
  trap cleanup_requeue_watchdog EXIT
fi

collect_one_chrom() {
  local chrom="$1"
  local chrom_dir="$OUTPUT_ROOT/$SPECIES/$MODE/$chrom"
  local work_chrom="$WORK_RESULTS_ROOT/$MODE/$chrom"
  local final_table="$work_chrom/tables/all_arm1000_contained_filtered_compact.tsv"
  local snapshot_summary="$work_chrom/snapshot_completeness.json"
  local task_ids_file="$chrom_dir/collect_task_ids.snapshot.txt"

  if [[ -s "$final_table" && -s "$snapshot_summary" ]]; then
    echo "skip completed snapshot $SPECIES $chrom"
    return 0
  fi

  "$PYTHON" - "$MANIFEST" "$SPECIES" "$chrom" "$task_ids_file" "$EXCLUDE_TASK_IDS" <<'PY'
import csv
import sys
from pathlib import Path

manifest, species, chrom, output, excluded = sys.argv[1:]
excluded_ids = {value for value in excluded.split(",") if value}
included = []
with open(manifest, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["species"] != species or row["chrom"] != chrom:
            continue
        task_id = row["task_id"]
        if task_id in excluded_ids:
            continue
        root = Path(row["output_base"]) / "dup_cache_only" / chrom / "task_outputs" / f"task_{task_id}"
        if (root / "parsed_calls.tsv").is_file() and (root / "run_status.tsv").is_file():
            included.append(task_id)
if not included:
    raise SystemExit(f"no readable task outputs for {species} {chrom}")
Path(output).write_text("".join(f"{task_id}\n" for task_id in included))
print(f"snapshot task outputs: {species} {chrom} included={len(included)}")
PY

  export REPO_ROOT TACC_SCRIPT_DIR PYTHON
  export OUTPUT_BASE="$OUTPUT_ROOT/$SPECIES"
  export CHROM="$chrom" MODE
  export D_VALUES="$chrom_dir/d_values_step2000.txt"
  export TASK_IDS_FILE="$task_ids_file"
  export MIN_REPORT_ARM=1000
  export DW_IRF_COPY_COMPACT_TO_WORK=1
  export DW_IRF_WORK_RESULTS_ROOT="$WORK_RESULTS_ROOT"
  export DW_IRF_KEEP_TASK_INTERMEDIATES=1
  export DW_IRF_SCRATCH_ROOT="${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}}"

  "$TACC_SCRIPT_DIR/collect_chrom_sweep.sh"

  # This combined input can be many gigabytes and is reproducible from the
  # compact task files. Keep task outputs, but remove the temporary concat.
  rm -f "$chrom_dir/all_task_calls.tsv"

  "$PYTHON" - "$MANIFEST" "$SPECIES" "$chrom" "$task_ids_file" \
    "$work_chrom/all_run_status.tsv" "$snapshot_summary" "$EXCLUDE_TASK_IDS" <<'PY'
import csv
import json
import sys
from pathlib import Path

manifest, species, chrom, ids_path, status_path, output, excluded = sys.argv[1:]
included = {line.strip() for line in Path(ids_path).read_text().splitlines() if line.strip()}
excluded_ids = {value for value in excluded.split(",") if value}
expected = []
expected_d_runs = 0
with open(manifest, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["species"] == species and row["chrom"] == chrom:
            expected.append(row["task_id"])
            expected_d_runs += int(row["n_d_values"])
with open(status_path, newline="") as handle:
    statuses = list(csv.DictReader(handle, delimiter="\t"))
exit_counts = {}
for row in statuses:
    code = row["exit_code"]
    exit_counts[code] = exit_counts.get(code, 0) + 1
data = {
    "species": species,
    "chromosome": chrom,
    "snapshot": True,
    "expected_tasks": len(expected),
    "included_task_outputs": len(included),
    "missing_task_ids": sorted(set(expected) - included, key=int),
    "explicitly_excluded_task_ids": sorted(excluded_ids & set(expected), key=int),
    "expected_d_runs": expected_d_runs,
    "observed_d_runs": len(statuses),
    "exit_code_counts": exit_counts,
}
Path(output).write_text(json.dumps(data, indent=2) + "\n")
PY
}

pending_chroms=()
for chrom in "${species_chroms[@]}"; do
  work_chrom="$WORK_RESULTS_ROOT/$MODE/$chrom"
  if [[ ! -s "$work_chrom/tables/all_arm1000_contained_filtered_compact.tsv" || \
        ! -s "$work_chrom/snapshot_completeness.json" ]]; then
    pending_chroms+=("$chrom")
  fi
done

if (( ${#pending_chroms[@]} > 0 )); then
  batch_size="$COLLECT_CHROMS_PER_RUN"
  if (( batch_size > ${#pending_chroms[@]} )); then
    batch_size=${#pending_chroms[@]}
  fi
  batch=("${pending_chroms[@]:0:batch_size}")
  echo "collecting ${#batch[@]} chromosomes with parallelism=$COLLECT_PARALLELISM"

  if (( COLLECT_PARALLELISM > 1 )); then
    export SPECIES REPO_ROOT TACC_SCRIPT_DIR EXP_DIR OUTPUT_ROOT NUCLEAR_TSV
    export MANIFEST WORK_RESULTS_ROOT EXCLUDE_TASK_IDS PYTHON MODE
    export -f collect_one_chrom
    printf '%s\n' "${batch[@]}" \
      | xargs -n 1 -P "$COLLECT_PARALLELISM" bash -c 'collect_one_chrom "$1"' _
  else
    for chrom in "${batch[@]}"; do
      collect_one_chrom "$chrom"
    done
  fi
fi

completed=$(find "$WORK_RESULTS_ROOT/$MODE" -name snapshot_completeness.json -type f | wc -l)
if (( completed < ${#species_chroms[@]} )); then
  echo "checkpointed $completed/${#species_chroms[@]} compact chromosomes for $SPECIES"
  request_requeue
  exit 0
fi

"$PYTHON" - "$NUCLEAR_TSV" "$SPECIES" "$WORK_RESULTS_ROOT" <<'PY'
import csv
import hashlib
import json
import sys
from pathlib import Path

nuclear_tsv, species, root = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
with nuclear_tsv.open(newline="") as handle:
    chroms = [r["chromosome"] for r in csv.DictReader(handle, delimiter="\t") if r["species"] == species]
output = root / f"{species}.snapshot.all_arm1000_contained_filtered_compact.tsv"
fieldnames = None
rows_written = 0
completeness = []
with output.open("w", newline="") as out:
    writer = None
    for chrom in chroms:
        table = root / "dup_cache_only" / chrom / "tables" / "all_arm1000_contained_filtered_compact.tsv"
        summary = root / "dup_cache_only" / chrom / "snapshot_completeness.json"
        completeness.append(json.loads(summary.read_text()))
        with table.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if fieldnames is None:
                fieldnames = reader.fieldnames
                writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
                writer.writeheader()
            elif reader.fieldnames != fieldnames:
                raise SystemExit(f"header mismatch: {table}")
            for row in reader:
                writer.writerow(row)
                rows_written += 1
digest = hashlib.sha256(output.read_bytes()).hexdigest()
summary = {
    "species": species,
    "snapshot": True,
    "chromosomes": len(chroms),
    "final_calls": rows_written,
    "expected_tasks": sum(x["expected_tasks"] for x in completeness),
    "included_task_outputs": sum(x["included_task_outputs"] for x in completeness),
    "expected_d_runs": sum(x["expected_d_runs"] for x in completeness),
    "observed_d_runs": sum(x["observed_d_runs"] for x in completeness),
    "catalogue": str(output),
    "sha256": digest,
}
(root / f"{species}.snapshot.compact_catalogue_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, sort_keys=True))
PY

zstd -T"${SLURM_CPUS_PER_TASK:-8}" -6 -f \
  "$WORK_RESULTS_ROOT/${SPECIES}.snapshot.all_arm1000_contained_filtered_compact.tsv" \
  -o "$WORK_RESULTS_ROOT/${SPECIES}.snapshot.all_arm1000_contained_filtered_compact.tsv.zst"
zstd -t -q "$WORK_RESULTS_ROOT/${SPECIES}.snapshot.all_arm1000_contained_filtered_compact.tsv.zst"
