#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXP_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$EXP_DIR/../.." && pwd)}"
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:-${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/tacc}"
NUCLEAR_TSV="${NUCLEAR_TSV:-$EXP_DIR/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"
OUTPUT_ROOT="${OUTPUT_ROOT:?OUTPUT_ROOT is required}"
MODE="${MODE:-dup_cache_only}"
D_STEP="${D_STEP:-2000}"
MIN_REPORT_ARM="${MIN_REPORT_ARM:-1000}"
PYTHON="${PYTHON:-python3}"
SPECIES_FILTER="${SPECIES_FILTER:-}"

if [[ ! -s "$NUCLEAR_TSV" ]]; then
  echo "Missing nuclear chromosome table: $NUCLEAR_TSV" >&2
  exit 2
fi

cd "$REPO_ROOT"
awk -v s="$SPECIES_FILTER" 'BEGIN{FS="\t"} NR > 1 && (s == "" || $1 == s || $2 == s) {print $1 "\t" $4}' "$NUCLEAR_TSV" |
  while IFS=$'\t' read -r species chrom; do
    export OUTPUT_BASE="$OUTPUT_ROOT/$species"
    export CHROM="$chrom"
    export D_VALUES="$OUTPUT_BASE/$MODE/$CHROM/d_values_step${D_STEP}.txt"
    export MODE D_STEP MIN_REPORT_ARM PYTHON TACC_SCRIPT_DIR REPO_ROOT
    "$TACC_SCRIPT_DIR/collect_chrom_sweep.sh"
  done
