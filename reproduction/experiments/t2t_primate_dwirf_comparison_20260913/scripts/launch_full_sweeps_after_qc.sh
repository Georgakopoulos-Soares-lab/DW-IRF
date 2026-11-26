#!/usr/bin/env bash
set -euo pipefail

# Slurm-dependent launcher. Submit this as a small job with dependency on:
#   1. full input preparation/QC
#   2. one chromosome end-to-end smoke test
# It submits the full six-species chromosome-level DW-IRF sweep only after both
# gates have succeeded.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXP_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$EXP_DIR/../.." && pwd)}"

DATA_ROOT="${DATA_ROOT:-$REPO_ROOT/data/t2t_primates_primary}"
OUTPUT_ROOT="${OUTPUT_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/t2t_primate_dwirf_comparison_20260913_full}"
NUCLEAR_TSV="${NUCLEAR_TSV:-$EXP_DIR/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"

if [[ ! -s "$NUCLEAR_TSV" ]]; then
  echo "Missing nuclear chromosome table: $NUCLEAR_TSV" >&2
  exit 2
fi

for expected in chimpanzee bonobo gorilla sumatran_orangutan bornean_orangutan siamang; do
  n=$(awk -v s="$expected" 'NR > 1 && $1 == s {n++} END {print n+0}' "$NUCLEAR_TSV")
  if [[ "$n" -lt 1 ]]; then
    echo "Missing prepared chromosomes for $expected in $NUCLEAR_TSV" >&2
    exit 2
  fi
done

mkdir -p "$OUTPUT_ROOT"
ACCOUNT="${ACCOUNT:-${SBATCH_ACCOUNT:?Set SBATCH_ACCOUNT or ACCOUNT}}" \
PARTITION="${PARTITION:-gg}" \
DATA_ROOT="$DATA_ROOT" \
OUTPUT_ROOT="$OUTPUT_ROOT" \
DW_IRF_SCRATCH_ROOT="${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}}" \
DW_IRF_RUN_GROUP="${DW_IRF_RUN_GROUP:-t2t_primate_dwirf_full_20260913}" \
DW_IRF_MAX_CONCURRENT_D="${DW_IRF_MAX_CONCURRENT_D:-48}" \
RUN_PARALLELISM="${RUN_PARALLELISM:-48}" \
"$SCRIPT_DIR/submit_nonhuman_primate_sweeps.sh"

job_table="$OUTPUT_ROOT/full_sweep_job_ids.tsv"
printf "species\tchrom\tjob_id\toutput_dir\n" > "$job_table"
find "$OUTPUT_ROOT" -path "*/dup_cache_only/submitted_jobs.tsv" -print | sort | while read -r submitted; do
  species="$(basename "$(dirname "$(dirname "$submitted")")")"
  awk -v s="$species" 'NR > 1 {print s "\t" $2 "\t" $3 "\t" $5}' "$submitted" >> "$job_table"
done

echo "Full sweep jobs:"
cat "$job_table"
