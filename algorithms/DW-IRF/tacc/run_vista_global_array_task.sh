#!/usr/bin/env bash
set -euo pipefail

MANIFEST="${MANIFEST:?MANIFEST is required}"
TASK_ID="${SLURM_ARRAY_TASK_ID:-${TASK_ID:?TASK_ID or SLURM_ARRAY_TASK_ID is required}}"
TASK_OFFSET="${TASK_OFFSET:-0}"
TASK_ID=$((TASK_ID + TASK_OFFSET))
row=$(awk -F '\t' -v target="$TASK_ID" 'NR > 1 && $1 == target {print; exit}' "$MANIFEST")
if [[ -z "$row" ]]; then
  echo "No manifest row for task $TASK_ID" >&2
  exit 2
fi
header=$(head -n 1 "$MANIFEST")
if [[ "$header" == task_id$'\t'species$'\t'* ]]; then
  IFS=$'\t' read -r _ SPECIES CHROM _ BATCH_FILE _ OUTPUT_BASE CHROM_FASTA_DIR CHROM_FASTA_SUFFIX _ <<< "$row"
  export SPECIES OUTPUT_BASE CHROM_FASTA_DIR CHROM_FASTA_SUFFIX
else
  IFS=$'\t' read -r _ CHROM _ BATCH_FILE _ _ <<< "$row"
fi
export CHROM BATCH_FILE
export DW_IRF_TASK_ID="$TASK_ID"
export BUILD_FIRST=0
exec "${TACC_SCRIPT_DIR:?TACC_SCRIPT_DIR is required}/run_chrom_d_batch.sh"
