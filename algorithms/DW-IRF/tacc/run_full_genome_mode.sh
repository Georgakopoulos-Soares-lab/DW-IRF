#!/usr/bin/env bash
set -euo pipefail

MODE="${MODE:-${1:-}}"
if [[ "$MODE" != "dup_cache_only" ]]; then
  echo "usage: MODE=dup_cache_only $0" >&2
  exit 2
fi

LOCAL_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${TACC_SCRIPT_DIR:-}" ]]; then
  SCRIPT_DIR="$TACC_SCRIPT_DIR"
elif [[ -x "$LOCAL_SCRIPT_DIR/generate_d_values.py" ]]; then
  SCRIPT_DIR="$LOCAL_SCRIPT_DIR"
else
  echo "TACC_SCRIPT_DIR or REPO_ROOT must be exported when Slurm runs a copied job script." >&2
  echo "Expected helper scripts under: \$REPO_ROOT/algorithms/DW-IRF/tacc" >&2
  exit 2
fi
REPO_ROOT="${REPO_ROOT:-$(cd "$SCRIPT_DIR/../../.." && pwd)}"
TACC_SCRIPT_DIR="$SCRIPT_DIR"
export TACC_SCRIPT_DIR
source "$TACC_SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy
PYTHON="${PYTHON:-python3}"

FULL_FASTA="${FULL_FASTA:-$REPO_ROOT/data/t2t_hs1/hs1.fa.gz}"
CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$REPO_ROOT/data/t2t_hs1/chromosomes}"
CHROM_FASTA_SUFFIX="${CHROM_FASTA_SUFFIX:-.hs1.fa}"
OUTPUT_BASE="${OUTPUT_BASE:-$DW_IRF_RUN_ROOT/full_genome_sweep}"
MODE_OUTPUT_ROOT="$OUTPUT_BASE/$MODE"

CHROMS="${CHROMS:-chrY chrX chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22}"
D_STEP="${D_STEP:-2000}"
NUM_BATCHES="${NUM_BATCHES:-256}"
RUN_PARALLELISM="${RUN_PARALLELISM:-$DW_IRF_MAX_CONCURRENT_D}"
if [[ "$RUN_PARALLELISM" -gt "$DW_IRF_MAX_CONCURRENT_D" ]]; then
  echo "DW-IRF warning: capping RUN_PARALLELISM=$RUN_PARALLELISM to DW_IRF_MAX_CONCURRENT_D=$DW_IRF_MAX_CONCURRENT_D" >&2
  RUN_PARALLELISM="$DW_IRF_MAX_CONCURRENT_D"
fi
W="${W:-1200}"
INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${TUPLE_INDEX:-3}"
MIN_REPORT_ARM="${MIN_REPORT_ARM:-1000}"
TIMEOUT_SECONDS="${TIMEOUT_SECONDS:-0}"

cd "$REPO_ROOT"
mkdir -p "$MODE_OUTPUT_ROOT" "$CHROM_FASTA_DIR"
dwirf_assert_scratch_path "OUTPUT_BASE" "$OUTPUT_BASE"
dwirf_assert_scratch_path "MODE_OUTPUT_ROOT" "$MODE_OUTPUT_ROOT"
dwirf_check_scratch_space "$MODE_OUTPUT_ROOT"
dwirf_write_env_snapshot "$MODE_OUTPUT_ROOT/environment_snapshot.txt"
if [[ "$DW_IRF_DRY_RUN" == "1" ]]; then
  echo "DW-IRF dry run: mode=$MODE output_root=$MODE_OUTPUT_ROOT chroms=$CHROMS parallelism=$RUN_PARALLELISM"
  exit 0
fi
make -C "$TACC_SCRIPT_DIR/../full_source" dw_irf

git_hash="NA"
if command -v git >/dev/null 2>&1; then
  git_hash=$(git rev-parse --short HEAD 2>/dev/null || echo NA)
fi

case "$MODE" in
  dup_cache_only)
    export DW_IRF_CAP_INWARD_ALIGNMENT=0
    export DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS=1
    export DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS="${DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS:-${DW_IRF_DUP_REJECTION_CACHE_RADIUS:-1200}}"
    export DW_IRF_DUP_REJECTION_CACHE_RADIUS="$DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS"
    ;;
esac

export DW_IRF_MIN_REPORT_ARM="$MIN_REPORT_ARM"
export DW_IRF_POST_ALIGNOUT_CONTAINMENT="${DW_IRF_POST_ALIGNOUT_CONTAINMENT:-1}"
export DW_IRF_TUPLE_INDEX="$TUPLE_INDEX"
export DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER="${DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER:-1}"

echo "DW-IRF full-genome mode: $MODE"
echo "chromosomes: $CHROMS"
echo "output root: $MODE_OUTPUT_ROOT"
echo "run parallelism per chromosome: $RUN_PARALLELISM"

for CHROM in $CHROMS; do
  chrom_start_epoch=$(date +%s)
  chrom_start_iso=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
  CHROM_DIR="$MODE_OUTPUT_ROOT/$CHROM"
  RUNS_DIR="$CHROM_DIR/runs"
  TABLES_DIR="$CHROM_DIR/tables"
  LOGS_DIR="$CHROM_DIR/logs"
  mkdir -p "$RUNS_DIR" "$TABLES_DIR" "$LOGS_DIR"

  if [[ -s "$CHROM_DIR/sweep_summary.json" ]]; then
    if "$PYTHON" - "$CHROM_DIR/sweep_summary.json" <<'PY'
import json, sys
data = json.load(open(sys.argv[1]))
failed = int(data.get("failed_runs", 1) or 0)
successful = int(data.get("successful_runs", 0) or 0)
d_values = data.get("d_values")
d_values = int(d_values) if d_values not in (None, "NA") else -1
raise SystemExit(0 if failed == 0 and d_values == successful and successful > 0 else 1)
PY
    then
      echo "[$(date)] skipping completed $MODE $CHROM"
      continue
    fi
  fi

  CHROM_FASTA="$CHROM_FASTA_DIR/${CHROM}${CHROM_FASTA_SUFFIX}"
  if [[ ! -s "$CHROM_FASTA" ]]; then
    if [[ ! -s "$FULL_FASTA" ]]; then
      echo "Missing full FASTA for extraction: $FULL_FASTA" >&2
      exit 2
    fi
    "$PYTHON" "$SCRIPT_DIR/extract_chrom_fasta.py" --source "$FULL_FASTA" --chrom "$CHROM" --out "$CHROM_FASTA" | tee "$LOGS_DIR/extract_${CHROM}.log"
  fi

  D_VALUES="$CHROM_DIR/d_values_step${D_STEP}.txt"
  BATCH_DIR="$CHROM_DIR/d_batches_step${D_STEP}"
  "$PYTHON" "$SCRIPT_DIR/generate_d_values.py" --fasta "$CHROM_FASTA" --chrom "$CHROM" --out "$D_VALUES" --out-dir "$CHROM_DIR" --d-step "$D_STEP" --w "$W" --interval-size "$INTERVAL_SIZE" > "$LOGS_DIR/generate_d_values.log"
  "$PYTHON" "$SCRIPT_DIR/make_d_batches.py" --d-values "$D_VALUES" --out-dir "$BATCH_DIR" --num-batches "$NUM_BATCHES" > "$LOGS_DIR/make_d_batches.log"

  chrom_meta="$CHROM_DIR/chromosome_run_metadata.json"
  cat > "$chrom_meta" <<EOF
{
  "mode": "$MODE",
  "chrom": "$CHROM",
  "start_time_utc": "$chrom_start_iso",
  "repo_root": "$REPO_ROOT",
  "git_commit_hash": "$git_hash",
  "full_fasta": "$FULL_FASTA",
  "chromosome_fasta": "$CHROM_FASTA",
  "output_dir": "$CHROM_DIR",
  "d_step": $D_STEP,
  "w": $W,
  "interval_size": $INTERVAL_SIZE,
  "tuple_index": $TUPLE_INDEX,
  "min_report_arm": $MIN_REPORT_ARM,
  "run_parallelism": $RUN_PARALLELISM,
  "num_batches": $NUM_BATCHES,
  "slurm_job_id": "${SLURM_JOB_ID:-NA}",
  "slurm_array_task_id": "${SLURM_ARRAY_TASK_ID:-NA}",
  "dw_irf_env": {
    "DW_IRF_CAP_INWARD_ALIGNMENT": "${DW_IRF_CAP_INWARD_ALIGNMENT:-}",
    "DW_IRF_ALIGNMENT_CAP_EXTRA": "${DW_IRF_ALIGNMENT_CAP_EXTRA:-}",
    "DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS": "${DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS:-}",
    "DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS": "${DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS:-}",
    "DW_IRF_DUP_REJECTION_CACHE_RADIUS": "${DW_IRF_DUP_REJECTION_CACHE_RADIUS:-}",
    "DW_IRF_MIN_REPORT_ARM": "${DW_IRF_MIN_REPORT_ARM:-}",
    "DW_IRF_POST_ALIGNOUT_CONTAINMENT": "${DW_IRF_POST_ALIGNOUT_CONTAINMENT:-}",
    "DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER": "${DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER:-}"
  }
}
EOF

  export REPO_ROOT
  export FASTA="$CHROM_FASTA"
  export OUTPUT_ROOT="$CHROM_DIR"
  export W INTERVAL_SIZE TUPLE_INDEX PYTHON
  export CHROM
  export BUILD_FIRST=0
  export TIMEOUT_SECONDS
  export DW_IRF_SCRATCH_ROOT DW_IRF_RUN_GROUP DW_IRF_RUN_ROOT DW_IRF_MAX_CONCURRENT_D

  echo "[$(date)] starting $MODE $CHROM"
  while read -r batch_file; do
    [[ -s "$batch_file" ]] || continue
    xargs -n 1 -P "$RUN_PARALLELISM" "$SCRIPT_DIR/run_one_d.sh" < "$batch_file"
  done < <(find "$BATCH_DIR" -name 'batch_*.txt' | sort)

  "$PYTHON" "$SCRIPT_DIR/compact_stream_filter_existing.py" \
    --runs-root "$RUNS_DIR" \
    --out-dir "$CHROM_DIR" \
    --d-values "$D_VALUES" \
    --min-arm-len "$MIN_REPORT_ARM" \
    --containment-tolerance-bp 0 | tee "$LOGS_DIR/collect.log"

  chrom_end_epoch=$(date +%s)
  chrom_end_iso=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
  "$PYTHON" - "$chrom_meta" "$chrom_end_iso" "$chrom_start_epoch" "$chrom_end_epoch" <<'PY'
import json, sys
path, end_iso, start_epoch, end_epoch = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
data = json.load(open(path))
data["end_time_utc"] = end_iso
data["runtime_seconds"] = end_epoch - start_epoch
data["exit_status"] = 0
with open(path, "w") as out:
    json.dump(data, out, indent=2)
    out.write("\n")
PY
  echo "[$(date)] finished $MODE $CHROM"
done

"$PYTHON" - "$MODE_OUTPUT_ROOT" $CHROMS <<'PY'
import csv, json, sys
from pathlib import Path
root = Path(sys.argv[1])
chroms = sys.argv[2:]
rows = []
for chrom in chroms:
    cdir = root / chrom
    summ = cdir / "sweep_summary.json"
    meta = cdir / "chromosome_run_metadata.json"
    s = json.load(open(summ)) if summ.exists() else {}
    m = json.load(open(meta)) if meta.exists() else {}
    rows.append({
        "mode": root.name,
        "chrom": chrom,
        "runtime_seconds": m.get("runtime_seconds", "NA"),
        "d_values": s.get("d_values", "NA"),
        "successful_runs": s.get("successful_runs", "NA"),
        "failed_runs": s.get("failed_runs", "NA"),
        "raw_call_count": s.get("raw_call_count", "NA"),
        "arm_ge_1000_raw_call_count": s.get("arm_ge_1000_raw_call_count", s.get("input_arm_ge_1000_calls", s.get("arm_ge_1000_calls", "NA"))),
        "contained_filter_final_count": s.get("contained_filter_final_count", "NA"),
        "number_removed_by_containment": s.get("number_removed_by_containment", "NA"),
    })
out_path = root / "full_genome_mode_summary.tsv"
with out_path.open("w", newline="") as out:
    writer = csv.DictWriter(out, delimiter="\t", fieldnames=list(rows[0].keys()) if rows else ["mode","chrom"])
    writer.writeheader()
    writer.writerows(rows)
print(out_path)
PY
