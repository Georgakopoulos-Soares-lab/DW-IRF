#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXPERIMENT="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="$(cd "$EXPERIMENT/../.." && pwd)"
SOURCE_SCRIPTS="${DWIRF_P1_SOURCE_SCRIPTS:-$REPO_ROOT/experiments/p1_hprc_10sample/scripts}"

for helper in select_samples.py fetch_ncbi_reports.py run_with_memory_guard.sh; do
  if [[ ! -f "$SOURCE_SCRIPTS/$helper" ]]; then
    printf 'Missing P1 helper %s. Set DWIRF_P1_SOURCE_SCRIPTS to the original helper directory.\n' "$helper" >&2
    exit 1
  fi
done
for manifest in assemblies_release2_v1.0.index.csv hprc_release2_sample_metadata.csv; do
  if [[ ! -f "$EXPERIMENT/metadata/$manifest" ]]; then
    printf 'Missing P1 input %s. Stage the original manifest in %s/metadata.\n' "$manifest" "$EXPERIMENT" >&2
    exit 1
  fi
done

SELECTED="$EXPERIMENT/male_chrY_haplotypes.tsv"
FULL_CANDIDATES="$EXPERIMENT/metadata/chrY_candidate_contigs.male_hap1.tsv"
MEMORY_LIMIT_GB="${MEMORY_LIMIT_GB:-32}"

python3 "$SOURCE_SCRIPTS/select_samples.py" \
  --assemblies "$EXPERIMENT/metadata/assemblies_release2_v1.0.index.csv" \
  --samples "$EXPERIMENT/metadata/hprc_release2_sample_metadata.csv" \
  --output "$SELECTED" \
  --all-male-chry

TOTAL_LIMIT="$(( $(wc -l < "$SELECTED") - 1 ))"
USER_LIMIT="${LIMIT:-}"
LIMIT="${USER_LIMIT:-$TOTAL_LIMIT}"
CANDIDATES="$FULL_CANDIDATES"

if [[ ! -s "$FULL_CANDIDATES" ]]; then
  if [[ -n "$USER_LIMIT" && "$LIMIT" != "$TOTAL_LIMIT" ]]; then
    mkdir -p "$EXPERIMENT/tmp"
    PREFIX_SELECTED="$EXPERIMENT/tmp/male_chrY_selected_limit_${LIMIT}.tsv"
    head -n "$(( LIMIT + 1 ))" "$SELECTED" > "$PREFIX_SELECTED"
    CANDIDATES="$EXPERIMENT/metadata/chrY_candidate_contigs.male_hap1.limit_${LIMIT}.tsv"
    SELECTED="$PREFIX_SELECTED"
  fi
  if [[ ! -s "$CANDIDATES" ]]; then
    python3 "$SOURCE_SCRIPTS/fetch_ncbi_reports.py" \
      --selected "$SELECTED" \
      --output-dir "$EXPERIMENT/ncbi_reports" \
      --candidate-output "$CANDIDATES"
  fi
fi

EXPERIMENT="$EXPERIMENT" \
SELECTED="$SELECTED" \
CANDIDATE_CONTIGS="$CANDIDATES" \
LIMIT="$LIMIT" \
MEMORY_LIMIT_GB="$MEMORY_LIMIT_GB" \
COMPACT_OUTPUT=1 \
KEY_BY_HAPLOTYPE=1 \
SKIP_PLOTS=1 \
  "$SOURCE_SCRIPTS/run_with_memory_guard.sh"
