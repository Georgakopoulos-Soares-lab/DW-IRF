#!/usr/bin/env bash
set -euo pipefail

SPECIES="${SPECIES:?SPECIES is required}"
LOCAL_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$LOCAL_SCRIPT_DIR/../../.." && pwd)}"
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:-$LOCAL_SCRIPT_DIR}"
EXP_DIR="${EXP_DIR:-$REPO_ROOT/reproduction/experiments/t2t_primate_dwirf_comparison_20260913}"
OUTPUT_ROOT="${OUTPUT_ROOT:?Set OUTPUT_ROOT to the completed sweep directory}"
NUCLEAR_TSV="${NUCLEAR_TSV:-$EXP_DIR/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"
MANIFEST="${MANIFEST:-$OUTPUT_ROOT/production_plan/global_task_manifest.tsv}"
WORK_RESULTS_ROOT="${WORK_RESULTS_ROOT:-$EXP_DIR/compact_results/$SPECIES}"
PYTHON="${PYTHON:-python3}"
COLLECT_MAX_SECONDS="${COLLECT_MAX_SECONDS:-3300}"
COLLECT_CHROMS_PER_RUN="${COLLECT_CHROMS_PER_RUN:-1}"
COLLECT_PARALLELISM="${COLLECT_PARALLELISM:-1}"
AUTO_REQUEUE="${AUTO_REQUEUE:-0}"
RESET_WORK_RESULTS="${RESET_WORK_RESULTS:-0}"
RESET_SCRATCH_RESULTS="${RESET_SCRATCH_RESULTS:-0}"
ZSTD_THREADS="${ZSTD_THREADS:-16}"
COPY_CHROM_RESULTS_TO_WORK="${COPY_CHROM_RESULTS_TO_WORK:-0}"
MIN_WORK_QUOTA_FREE_GB="${MIN_WORK_QUOTA_FREE_GB:-50}"
MIN_WORK_QUOTA_FREE_INODES="${MIN_WORK_QUOTA_FREE_INODES:-100000}"
START_EPOCH=$(date +%s)
COLLECTED_THIS_RUN=0

check_work_capacity() {
  local target="$1"
  local probe quota_line used_kb limit_kb used_files limit_files free_kb free_files
  probe="$target"
  while [[ ! -e "$probe" && "$probe" != "/" ]]; do
    probe=$(dirname "$probe")
  done

  # Lustre user quotas are the binding limits on TACC /work. On other
  # filesystems (including local tests), skip this optional quota check.
  if ! command -v lfs >/dev/null 2>&1; then
    return 0
  fi
  quota_line=$(
    lfs quota -u "$USER" "$probe" 2>/dev/null \
      | awk '$1 == "/work" {print $2, $4, $6, $8; exit}' \
      || true
  )
  if [[ -z "$quota_line" ]]; then
    return 0
  fi
  read -r used_kb limit_kb used_files limit_files <<< "$quota_line"
  if [[ -z "${used_kb:-}" || -z "${limit_kb:-}" || "$limit_kb" == "0" ]]; then
    return 0
  fi

  free_kb=$((limit_kb - used_kb))
  free_files=$((limit_files - used_files))
  if (( free_kb < MIN_WORK_QUOTA_FREE_GB * 1024 * 1024 )); then
    echo "Refusing /work write: quota headroom is $((free_kb / 1024 / 1024)) GiB" >&2
    return 1
  fi
  if (( free_files < MIN_WORK_QUOTA_FREE_INODES )); then
    echo "Refusing /work write: inode headroom is $free_files files" >&2
    return 1
  fi
  echo "/work quota guard: $((free_kb / 1024 / 1024)) GiB and $free_files files free"
}

for path in "$NUCLEAR_TSV" "$MANIFEST"; do
  if [[ ! -s "$path" ]]; then
    echo "Missing required input: $path" >&2
    exit 2
  fi
done

check_work_capacity "$WORK_RESULTS_ROOT"

# Refuse to collect a species until every manifest task has a complete,
# failure-free summary. This keeps postprocessing isolated from active sweeps.
"$PYTHON" - "$MANIFEST" "$SPECIES" <<'PY'
import csv
import json
import sys
from pathlib import Path

manifest = Path(sys.argv[1])
species = sys.argv[2]
total = complete = partial = 0
with manifest.open(newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["species"] != species:
            continue
        total += 1
        summary = (
            Path(row["output_base"])
            / "dup_cache_only"
            / row["chrom"]
            / "task_outputs"
            / f"task_{row['task_id']}"
            / "task_summary.json"
        )
        try:
            data = json.loads(summary.read_text())
            ok = (
                int(data.get("failed_d_runs", 1) or 0) == 0
                and int(data.get("completed_d_runs", 0) or 0) == int(row["n_d_values"])
            )
        except Exception:
            ok = False
        if ok:
            complete += 1
        elif summary.exists():
            partial += 1

print(f"species={species} total_tasks={total} complete_tasks={complete} partial_tasks={partial}")
if total == 0 or complete != total or partial:
    raise SystemExit(f"refusing incomplete collection for {species}")
PY

if [[ "$RESET_WORK_RESULTS" == "1" ]]; then
  expected_work_root="$EXP_DIR/compact_results/$SPECIES"
  if [[ "$WORK_RESULTS_ROOT" != "$expected_work_root" ]]; then
    echo "Refusing reset outside expected species compact root: $WORK_RESULTS_ROOT" >&2
    exit 2
  fi
  echo "removing stale compact results after complete-species validation: $WORK_RESULTS_ROOT"
  rm -rf "$WORK_RESULTS_ROOT"
fi

if [[ "$RESET_SCRATCH_RESULTS" == "1" ]]; then
  expected_scratch_root="$OUTPUT_ROOT/$SPECIES"
  if [[ ! -d "$expected_scratch_root/dup_cache_only" ]]; then
    echo "Refusing derived-results reset without species scratch root: $expected_scratch_root" >&2
    exit 2
  fi
  echo "removing stale derived scratch tables after complete-species validation: $expected_scratch_root"
  while IFS= read -r chrom; do
    chrom_root="$expected_scratch_root/dup_cache_only/$chrom"
    rm -rf "$chrom_root/tables"
    rm -f \
      "$chrom_root/all_task_calls.tsv" \
      "$chrom_root/all_run_status.tsv" \
      "$chrom_root/compact_filter_summary.json" \
      "$chrom_root/task_collection_summary.json"
  done < <(awk -F '\t' -v species="$SPECIES" 'NR > 1 && $1 == species {print $4}' "$NUCLEAR_TSV")
fi

mkdir -p "$WORK_RESULTS_ROOT"

if [[ "$COPY_CHROM_RESULTS_TO_WORK" == "1" ]]; then
  RESULT_TABLE_ROOT="$WORK_RESULTS_ROOT"
else
  RESULT_TABLE_ROOT="$OUTPUT_ROOT/$SPECIES"
fi

export REPO_ROOT TACC_SCRIPT_DIR OUTPUT_ROOT NUCLEAR_TSV PYTHON
export MODE=dup_cache_only D_STEP=2000 MIN_REPORT_ARM=1000
export SPECIES_FILTER="$SPECIES"
export DW_IRF_COPY_COMPACT_TO_WORK="$COPY_CHROM_RESULTS_TO_WORK"
export DW_IRF_WORK_RESULTS_ROOT="$WORK_RESULTS_ROOT"
export DW_IRF_KEEP_TASK_INTERMEDIATES=1
export DW_IRF_SCRATCH_ROOT="${DW_IRF_SCRATCH_ROOT:-${SCRATCH:-$OUTPUT_ROOT}}"
export DW_IRF_RUN_GROUP="${DW_IRF_RUN_GROUP:-t2t_primate_dwirf_global_chunks_20260913}"
export DW_IRF_RUN_ROOT="${DW_IRF_RUN_ROOT:-$OUTPUT_ROOT}"
export SPECIES MANIFEST WORK_RESULTS_ROOT RESULT_TABLE_ROOT MODE D_STEP

collect_one_chrom() {
  local chrom="$1"
  local result_chrom final_table final_summary status
  result_chrom="$RESULT_TABLE_ROOT/$MODE/$chrom"
  final_table="$result_chrom/tables/all_arm1000_contained_filtered_compact.tsv"
  final_summary="$result_chrom/compact_filter_summary.json"
  if [[ -s "$final_table" && -s "$final_summary" ]]; then
    echo "skip completed compact chromosome $SPECIES $chrom"
    return 0
  fi
  echo "collecting compact chromosome $SPECIES $chrom"
  export OUTPUT_BASE="$OUTPUT_ROOT/$SPECIES"
  export CHROM="$chrom"
  export D_VALUES="$OUTPUT_BASE/$MODE/$CHROM/d_values_step${D_STEP}.txt"
  export TASK_IDS_FILE="$OUTPUT_BASE/$MODE/$CHROM/collect_task_ids.active_manifest.txt"
  awk -F '\t' -v species="$SPECIES" -v chrom="$chrom" '
    NR > 1 && $2 == species && $3 == chrom {print $1}
  ' "$MANIFEST" > "$TASK_IDS_FILE"
  if "$TACC_SCRIPT_DIR/collect_chrom_sweep.sh"; then
    status=0
  else
    status=$?
  fi

  # This concat is reproducible from compact task outputs and can be many
  # gigabytes. Remove it on both success and failure.
  rm -f "$OUTPUT_BASE/$MODE/$CHROM/all_task_calls.tsv"
  return "$status"
}
export -f collect_one_chrom

species_chroms=()
while IFS= read -r chrom; do
  species_chroms+=("$chrom")
done < <(awk -F '\t' -v species="$SPECIES" '
  NR > 1 && $1 == species {print $4}
' "$NUCLEAR_TSV")

if (( COLLECT_PARALLELISM > 1 )); then
  printf '%s\n' "${species_chroms[@]}" \
    | xargs -n 1 -P "$COLLECT_PARALLELISM" bash -c 'collect_one_chrom "$1"' _
else
  for chrom in "${species_chroms[@]}"; do
    elapsed=$(( $(date +%s) - START_EPOCH ))
    if (( elapsed >= COLLECT_MAX_SECONDS )); then
      echo "collector reached ${elapsed}s before $SPECIES $chrom"
      if [[ "$AUTO_REQUEUE" == "1" && -n "${SLURM_JOB_ID:-}" ]]; then
        echo "requeueing collector job $SLURM_JOB_ID"
        scontrol requeue "$SLURM_JOB_ID"
      fi
      exit 0
    fi

    collect_one_chrom "$chrom"
    COLLECTED_THIS_RUN=$((COLLECTED_THIS_RUN + 1))

    if (( COLLECTED_THIS_RUN >= COLLECT_CHROMS_PER_RUN )); then
      completed_chroms=$(find "$RESULT_TABLE_ROOT/$MODE" \
        -path '*/tables/all_arm1000_contained_filtered_compact.tsv' -type f 2>/dev/null \
        | awk 'END {print NR + 0}')
      expected_chroms=$(awk -F '\t' -v species="$SPECIES" 'NR > 1 && $1 == species {n++} END {print n+0}' "$NUCLEAR_TSV")
      if [[ "$completed_chroms" != "$expected_chroms" ]]; then
        echo "checkpointed $completed_chroms/$expected_chroms compact chromosomes for $SPECIES"
        if [[ "$AUTO_REQUEUE" == "1" && -n "${SLURM_JOB_ID:-}" ]]; then
          echo "requeueing collector job $SLURM_JOB_ID after $COLLECTED_THIS_RUN chromosome(s)"
          scontrol requeue "$SLURM_JOB_ID"
        fi
        exit 0
      fi
    fi
  done
fi

completed_chroms=$(find "$RESULT_TABLE_ROOT/$MODE" \
  -path '*/tables/all_arm1000_contained_filtered_compact.tsv' -type f 2>/dev/null \
  | awk 'END {print NR + 0}')
expected_chroms=$(awk -F '\t' -v species="$SPECIES" 'NR > 1 && $1 == species {n++} END {print n+0}' "$NUCLEAR_TSV")
if [[ "$completed_chroms" != "$expected_chroms" ]]; then
  echo "collector stopped with $completed_chroms/$expected_chroms compact chromosomes for $SPECIES"
  exit 3
fi

# Stream one portable catalogue directly into zstd. This avoids creating a
# second, large uncompressed copy on /work.
catalogue_zst="$WORK_RESULTS_ROOT/${SPECIES}.all_arm1000_contained_filtered_compact.tsv.zst"
catalogue_partial="${catalogue_zst}.partial"
summary_path="$WORK_RESULTS_ROOT/${SPECIES}.compact_catalogue_summary.json"
check_work_capacity "$WORK_RESULTS_ROOT"
rm -f "$catalogue_partial"
if ! "$PYTHON" - "$NUCLEAR_TSV" "$SPECIES" "$RESULT_TABLE_ROOT" "$summary_path" <<'PY' \
  | zstd -T"$ZSTD_THREADS" -6 -q -o "$catalogue_partial"; then
import csv
import json
import sys
from pathlib import Path

nuclear_tsv = Path(sys.argv[1])
species = sys.argv[2]
result_root = Path(sys.argv[3])
summary_path = Path(sys.argv[4])

with nuclear_tsv.open(newline="") as handle:
    chroms = [
        row["chromosome"]
        for row in csv.DictReader(handle, delimiter="\t")
        if row["species"] == species
    ]

fieldnames = None
rows_written = 0
writer = None
for chrom in chroms:
    path = (
        result_root
        / "dup_cache_only"
        / chrom
        / "tables"
        / "all_arm1000_contained_filtered_compact.tsv"
    )
    if not path.exists():
        raise SystemExit(f"missing compact chromosome table: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise SystemExit(f"missing header: {path}")
        if fieldnames is None:
            fieldnames = reader.fieldnames
            writer = csv.DictWriter(
                sys.stdout, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
        elif reader.fieldnames != fieldnames:
            raise SystemExit(f"header mismatch: {path}")
        for row in reader:
            if int(float(row["min_arm_len"])) < 1000:
                raise SystemExit(f"sub-threshold call in {path}")
            writer.writerow(row)
            rows_written += 1

summary = {
    "species": species,
    "chromosomes": len(chroms),
    "final_calls": rows_written,
    "minimum_arm_bp": 1000,
    "catalogue": "pending compression verification",
    "task_intermediates_preserved_on_scratch": True,
    "per_chromosome_tables_copied_to_work": False,
}
summary_path.write_text(json.dumps(summary, indent=2) + "\n")
PY
  rm -f "$catalogue_partial"
  exit 1
fi
mv "$catalogue_partial" "$catalogue_zst"
zstd -t -q "$catalogue_zst"
"$PYTHON" - "$summary_path" "$catalogue_zst" <<'PY'
import hashlib
import json
import sys
from pathlib import Path

summary_path = Path(sys.argv[1])
archive = Path(sys.argv[2])
summary = json.loads(summary_path.read_text())
digest = hashlib.sha256()
with archive.open("rb") as handle:
    for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
        digest.update(chunk)
summary["catalogue"] = str(archive)
summary["catalogue_sha256"] = digest.hexdigest()
summary["compression"] = "zstd level 6"
summary_path.write_text(json.dumps(summary, indent=2) + "\n")
PY
cat "$summary_path"
