#!/usr/bin/env bash
set -euo pipefail

LOCAL_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${TACC_SCRIPT_DIR:-}" ]]; then
  SCRIPT_DIR="$TACC_SCRIPT_DIR"
elif [[ -x "$LOCAL_SCRIPT_DIR/compact_stream_filter_existing.py" ]]; then
  SCRIPT_DIR="$LOCAL_SCRIPT_DIR"
else
  echo "TACC_SCRIPT_DIR must be exported when Slurm runs a copied collector script." >&2
  exit 2
fi
REPO_ROOT="${REPO_ROOT:-$(cd "$SCRIPT_DIR/../../.." && pwd)}"
TACC_SCRIPT_DIR="$SCRIPT_DIR"
export TACC_SCRIPT_DIR
source "$SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy

MODE="${MODE:?MODE is required}"
CHROM="${CHROM:?CHROM is required}"
OUTPUT_BASE="${OUTPUT_BASE:-$DW_IRF_RUN_ROOT/full_genome_sweep_chrom_arrays}"
MIN_REPORT_ARM="${MIN_REPORT_ARM:-1000}"
PYTHON="${PYTHON:-python3}"
DW_IRF_KEEP_TASK_INTERMEDIATES="${DW_IRF_KEEP_TASK_INTERMEDIATES:-0}"
DW_IRF_CONTAINMENT_ENGINE="${DW_IRF_CONTAINMENT_ENGINE:-rtree}"

CHROM_DIR="$OUTPUT_BASE/$MODE/$CHROM"
D_VALUES="${D_VALUES:?D_VALUES is required}"
dwirf_assert_scratch_path "collector output base" "$OUTPUT_BASE"

cd "$REPO_ROOT"
mkdir -p "$CHROM_DIR/logs"
if [[ -d "$CHROM_DIR/task_outputs" ]]; then
  combine_args=(
    --task-root "$CHROM_DIR/task_outputs"
    --out-calls "$CHROM_DIR/all_task_calls.tsv"
    --out-status "$CHROM_DIR/all_run_status.tsv"
    --summary "$CHROM_DIR/task_collection_summary.json"
  )
  if [[ -n "${TASK_IDS_FILE:-}" ]]; then
    combine_args+=(--task-ids-file "$TASK_IDS_FILE")
  fi
  "$PYTHON" "$SCRIPT_DIR/combine_task_outputs.py" \
    "${combine_args[@]}"
  collection_source=(--input "$CHROM_DIR/all_task_calls.tsv")
else
  collection_source=(--runs-root "$CHROM_DIR/runs")
fi
"$PYTHON" "$SCRIPT_DIR/compact_stream_filter_existing.py" \
  "${collection_source[@]}" \
  --out-dir "$CHROM_DIR" \
  --d-values "$D_VALUES" \
  --min-arm-len "$MIN_REPORT_ARM" \
  --containment-engine "$DW_IRF_CONTAINMENT_ENGINE" \
  --containment-tolerance-bp 0 | tee "$CHROM_DIR/logs/collect.log"

if [[ "$DW_IRF_COPY_COMPACT_TO_WORK" == "1" ]]; then
  if [[ -z "${DW_IRF_WORK_RESULTS_ROOT:-}" ]]; then
    echo "DW-IRF error: DW_IRF_WORK_RESULTS_ROOT is required when DW_IRF_COPY_COMPACT_TO_WORK=1" >&2
    exit 2
  fi
  work_dir="$DW_IRF_WORK_RESULTS_ROOT/$MODE/$CHROM"
  mkdir -p "$work_dir"
  cp -R "$CHROM_DIR/tables" "$work_dir/" 2>/dev/null || true
  for file in "$CHROM_DIR"/*.json "$CHROM_DIR"/all_run_status.tsv "$CHROM_DIR"/logs/collect.log; do
    [[ -f "$file" ]] && cp "$file" "$work_dir/"
  done
  echo "DW-IRF copied compact collector outputs to $work_dir"
else
  echo "DW-IRF compact outputs remain on scratch: $CHROM_DIR"
fi

if [[ "$DW_IRF_KEEP_TASK_INTERMEDIATES" != "1" ]]; then
  rm -f "$CHROM_DIR/all_task_calls.tsv"
  rm -rf "$CHROM_DIR/task_outputs"
  rm -rf "$CHROM_DIR/tmp"
fi
