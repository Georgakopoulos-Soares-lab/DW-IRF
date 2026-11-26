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
PYTHON="${PYTHON:-python3}"
COLLECT_MAX_SECONDS="${COLLECT_MAX_SECONDS:-3300}"
COLLECT_CHROMS_PER_RUN="${COLLECT_CHROMS_PER_RUN:-1}"
COLLECT_PARALLELISM="${COLLECT_PARALLELISM:-1}"
AUTO_REQUEUE="${AUTO_REQUEUE:-0}"
RESET_WORK_RESULTS="${RESET_WORK_RESULTS:-0}"
ZSTD_THREADS="${ZSTD_THREADS:-16}"
START_EPOCH=$(date +%s)
COLLECTED_THIS_RUN=0

for path in "$NUCLEAR_TSV" "$MANIFEST"; do
  if [[ ! -s "$path" ]]; then
    echo "Missing required input: $path" >&2
    exit 2
  fi
done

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

mkdir -p "$WORK_RESULTS_ROOT"

export REPO_ROOT TACC_SCRIPT_DIR OUTPUT_ROOT NUCLEAR_TSV PYTHON
export MODE=dup_cache_only D_STEP=2000 MIN_REPORT_ARM=1000
export SPECIES_FILTER="$SPECIES"
export DW_IRF_COPY_COMPACT_TO_WORK=1
export DW_IRF_WORK_RESULTS_ROOT="$WORK_RESULTS_ROOT"
export DW_IRF_KEEP_TASK_INTERMEDIATES=1
export DW_IRF_SCRATCH_ROOT="${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}}"
export DW_IRF_RUN_GROUP="${DW_IRF_RUN_GROUP:-t2t_primate_dwirf_global_chunks_20260913}"
export DW_IRF_RUN_ROOT="${DW_IRF_RUN_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/t2t_primate_dwirf_global_chunks_20260913}"
export SPECIES MANIFEST WORK_RESULTS_ROOT MODE D_STEP

collect_one_chrom() {
  local chrom="$1"
  local work_chrom final_table final_summary
  work_chrom="$WORK_RESULTS_ROOT/$MODE/$chrom"
  final_table="$work_chrom/tables/all_arm1000_contained_filtered_compact.tsv"
  final_summary="$work_chrom/compact_filter_summary.json"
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
  "$TACC_SCRIPT_DIR/collect_chrom_sweep.sh"

  # The combined table is reproducible from compact task outputs and can be
  # many gigabytes. Preserve task outputs, but discard this temporary concat.
  rm -f "$OUTPUT_BASE/$MODE/$CHROM/all_task_calls.tsv"
}
export -f collect_one_chrom

mapfile -t species_chroms < <(awk -F '\t' -v species="$SPECIES" '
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
      completed_chroms=$(find "$WORK_RESULTS_ROOT/$MODE" \
        -path '*/tables/all_arm1000_contained_filtered_compact.tsv' -type f 2>/dev/null | wc -l)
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

completed_chroms=$(find "$WORK_RESULTS_ROOT/$MODE" \
  -path '*/tables/all_arm1000_contained_filtered_compact.tsv' -type f 2>/dev/null | wc -l)
expected_chroms=$(awk -F '\t' -v species="$SPECIES" 'NR > 1 && $1 == species {n++} END {print n+0}' "$NUCLEAR_TSV")
if [[ "$completed_chroms" != "$expected_chroms" ]]; then
  echo "collector stopped with $completed_chroms/$expected_chroms compact chromosomes for $SPECIES"
  exit 3
fi

# Produce one portable species catalogue in addition to the per-chromosome
# tables copied by collect_chrom_sweep.sh.
"$PYTHON" - "$NUCLEAR_TSV" "$SPECIES" "$WORK_RESULTS_ROOT" <<'PY'
import csv
import hashlib
import json
import sys
from pathlib import Path

nuclear_tsv = Path(sys.argv[1])
species = sys.argv[2]
work_root = Path(sys.argv[3])

with nuclear_tsv.open(newline="") as handle:
    chroms = [
        row["chromosome"]
        for row in csv.DictReader(handle, delimiter="\t")
        if row["species"] == species
    ]

output = work_root / f"{species}.all_arm1000_contained_filtered_compact.tsv"
fieldnames = None
rows_written = 0
with output.open("w", newline="") as out:
    writer = None
    for chrom in chroms:
        path = (
            work_root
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
                    out, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
            elif reader.fieldnames != fieldnames:
                raise SystemExit(f"header mismatch: {path}")
            for row in reader:
                if int(float(row["min_arm_len"])) < 1000:
                    raise SystemExit(f"sub-threshold call in {path}")
                writer.writerow(row)
                rows_written += 1

digest = hashlib.sha256(output.read_bytes()).hexdigest()
summary = {
    "species": species,
    "chromosomes": len(chroms),
    "final_calls": rows_written,
    "minimum_arm_bp": 1000,
    "catalogue": str(output),
    "sha256": digest,
    "task_intermediates_preserved_on_scratch": True,
}
(work_root / f"{species}.compact_catalogue_summary.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)
print(json.dumps(summary, sort_keys=True))
PY

catalogue="$WORK_RESULTS_ROOT/${SPECIES}.all_arm1000_contained_filtered_compact.tsv"
catalogue_zst="${catalogue}.zst"
zstd -T"$ZSTD_THREADS" -6 -f "$catalogue" -o "$catalogue_zst"
zstd -t -q "$catalogue_zst"
"$PYTHON" - "$WORK_RESULTS_ROOT/${SPECIES}.compact_catalogue_summary.json" "$catalogue_zst" <<'PY'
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
summary["catalogue_uncompressed_sha256"] = summary.pop("sha256")
summary["catalogue"] = str(archive)
summary["catalogue_sha256"] = digest.hexdigest()
summary["compression"] = "zstd level 6"
summary_path.write_text(json.dumps(summary, indent=2) + "\n")
PY
rm -f "$catalogue"
