#!/usr/bin/env bash
set -euo pipefail

# Submit one DW-IRF global D-batch array per non-human T2T primate species.
# Each array task processes one chromosome/D batch and uses the same production
# DW-IRF parameters as the human T2T sweep. Keep MAX_ARRAY_RUNNING modest:
# six species at the default 5-way cap gives up to 30 active nodes, leaving room
# below Vista's observed 40-job user cap for collectors and scheduler lag.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXP_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$EXP_DIR/../.." && pwd)}"

NUCLEAR_TSV="${NUCLEAR_TSV:-$EXP_DIR/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"
DATA_ROOT="${DATA_ROOT:-$REPO_ROOT/data/t2t_primates_primary}"
OUTPUT_ROOT="${OUTPUT_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/t2t_primate_dwirf_comparison_20260913_global_arrays}"
SUBMIT_SCRIPT="${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/tacc/submit_vista_global_dup_cache_sweep.sh"
SPECIES_FILTER="${SPECIES_FILTER:-}"

ACCOUNT="${ACCOUNT:-${SBATCH_ACCOUNT:?Set SBATCH_ACCOUNT or ACCOUNT}}"
PARTITION="${PARTITION:-gg}"
RUN_PARALLELISM="${RUN_PARALLELISM:-48}"
DW_IRF_MAX_CONCURRENT_D="${DW_IRF_MAX_CONCURRENT_D:-48}"
MAX_ARRAY_RUNNING="${MAX_ARRAY_RUNNING:-5}"
WALLTIME="${WALLTIME:-12:00:00}"
COLLECT_WALLTIME="${COLLECT_WALLTIME:-06:00:00}"
NUM_BATCHES_PER_CHROM="${NUM_BATCHES_PER_CHROM:-256}"
D_STEP="${D_STEP:-2000}"

if [[ ! -s "$NUCLEAR_TSV" ]]; then
  echo "Missing nuclear chromosome table: $NUCLEAR_TSV" >&2
  exit 2
fi

species_list=$(awk -v s="$SPECIES_FILTER" 'NR > 1 && (s == "" || $1 == s || $2 == s) {seen[$1]=1} END {for (x in seen) print x}' "$NUCLEAR_TSV" | sort)
if [[ -z "$species_list" ]]; then
  echo "No species matched SPECIES_FILTER='$SPECIES_FILTER' in $NUCLEAR_TSV" >&2
  exit 2
fi

mkdir -p "$OUTPUT_ROOT"

# Build once before any arrays can start. Individual array tasks use BUILD_FIRST=0.
make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" clean
make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" \
  CC=/usr/bin/gcc CFLAGS=-O2 LDFLAGS=-lm dw_irf

manifest="$OUTPUT_ROOT/species_array_submissions.tsv"
printf "species\tchrom_count\tarray_output_base\tnum_batches_per_chrom\tmax_array_running\tsubmission_json\n" > "$manifest"

for species in $species_list; do
  chroms=$(awk -v s="$species" 'NR > 1 && $1 == s {print $4}' "$NUCLEAR_TSV" | paste -sd' ' -)
  if [[ -z "$chroms" ]]; then
    echo "No chromosomes for $species" >&2
    exit 2
  fi
  chrom_count=$(wc -w <<<"$chroms" | tr -d ' ')
  species_output="$OUTPUT_ROOT/$species"
  chrom_fasta_dir="$DATA_ROOT/$species/chromosomes"
  if [[ ! -d "$chrom_fasta_dir" ]]; then
    echo "Missing chromosome FASTA directory for $species: $chrom_fasta_dir" >&2
    exit 2
  fi

  echo "Submitting global array for $species ($chrom_count chromosomes) to $species_output"
  ACCOUNT="$ACCOUNT" \
  PARTITION="$PARTITION" \
  REPO_ROOT="$REPO_ROOT" \
  OUTPUT_BASE="$species_output" \
  CHROM_FASTA_DIR="$chrom_fasta_dir" \
  CHROM_FASTA_SUFFIX=".fa" \
  CHROMS="$chroms" \
  DW_IRF_SCRATCH_ROOT="${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}}" \
  DW_IRF_RUN_GROUP="${DW_IRF_RUN_GROUP:-t2t_primate_dwirf_global_arrays_20260913}" \
  DW_IRF_MAX_CONCURRENT_D="$DW_IRF_MAX_CONCURRENT_D" \
  RUN_PARALLELISM="$RUN_PARALLELISM" \
  MAX_ARRAY_RUNNING="$MAX_ARRAY_RUNNING" \
  WALLTIME="$WALLTIME" \
  COLLECT_WALLTIME="$COLLECT_WALLTIME" \
  NUM_BATCHES_PER_CHROM="$NUM_BATCHES_PER_CHROM" \
  D_STEP="$D_STEP" \
  BUILD_BINARY=0 \
  "$SUBMIT_SCRIPT"

  printf "%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$species" "$chrom_count" "$species_output" "$NUM_BATCHES_PER_CHROM" "$MAX_ARRAY_RUNNING" "$species_output/submission.json" >> "$manifest"
done

echo "Species array submission manifest: $manifest"
