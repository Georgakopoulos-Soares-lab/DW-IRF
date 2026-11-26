#!/usr/bin/env bash
set -euo pipefail

# Submit one chromosome-level DW-IRF sweep per primary nuclear chromosome for
# the six non-human T2T primate primary assemblies prepared by
# prepare_primary_2bit_inputs.sh.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXP_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$EXP_DIR/../.." && pwd)}"

NUCLEAR_TSV="${NUCLEAR_TSV:-$EXP_DIR/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"
DATA_ROOT="${DATA_ROOT:-$REPO_ROOT/data/t2t_primates_primary}"
OUTPUT_ROOT="${OUTPUT_ROOT:-${DW_IRF_RUN_ROOT:-$REPO_ROOT/results}/t2t_primate_dwirf_comparison_20260913}"
SUBMIT_SCRIPT="${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/tacc/submit_full_genome_per_chrom_jobs.sh"
SPECIES_FILTER="${SPECIES_FILTER:-}"
SMOKE_TEST="${SMOKE_TEST:-0}"
DRY_RUN="${DRY_RUN:-0}"

if [[ ! -s "$NUCLEAR_TSV" ]]; then
  echo "Missing nuclear chromosome table: $NUCLEAR_TSV" >&2
  echo "Run prepare_primary_2bit_inputs.sh first." >&2
  exit 2
fi

species_list=$(awk -v s="$SPECIES_FILTER" 'NR > 1 && (s == "" || $1 == s || $2 == s) {seen[$1]=1} END {for (x in seen) print x}' "$NUCLEAR_TSV" | sort)
if [[ -z "$species_list" ]]; then
  echo "No species matched SPECIES_FILTER='$SPECIES_FILTER' in $NUCLEAR_TSV" >&2
  exit 2
fi

mkdir -p "$OUTPUT_ROOT"
run_tsv="$OUTPUT_ROOT/submission_manifest.tsv"
printf "species\tchrom_count\tchroms\toutput_base\tmode\tsmoke_test\tdry_run\n" > "$run_tsv"

for species in $species_list; do
  chroms=$(awk -v s="$species" 'NR > 1 && $1 == s {print $4}' "$NUCLEAR_TSV" | paste -sd' ' -)
  if [[ -z "$chroms" ]]; then
    echo "No chromosomes for $species" >&2
    exit 2
  fi
  if [[ "$SMOKE_TEST" == "1" ]]; then
    chroms=$(awk -v s="$species" 'NR > 1 && $1 == s {print $4 "\t" $5}' "$NUCLEAR_TSV" | sort -k2,2n | awk 'NR == 1 {print $1}')
  fi
  chrom_count=$(wc -w <<<"$chroms" | tr -d ' ')
  species_output="$OUTPUT_ROOT/$species"
  chrom_fasta_dir="$DATA_ROOT/$species/chromosomes"
  if [[ ! -d "$chrom_fasta_dir" ]]; then
    echo "Missing chromosome FASTA directory for $species: $chrom_fasta_dir" >&2
    exit 2
  fi

  printf "%s\t%s\t%s\t%s\tdup_cache_only\t%s\t%s\n" "$species" "$chrom_count" "$chroms" "$species_output" "$SMOKE_TEST" "$DRY_RUN" >> "$run_tsv"
  echo "Submitting $species ($chrom_count chromosomes) to $species_output"
  MODE=dup_cache_only \
  OUTPUT_BASE="$species_output" \
  CHROMS="$chroms" \
  CHROM_FASTA_DIR="$chrom_fasta_dir" \
  CHROM_FASTA_SUFFIX=".fa" \
  DRY_RUN="$DRY_RUN" \
  "$SUBMIT_SCRIPT" dup_cache_only
done

echo "Submission manifest: $run_tsv"
