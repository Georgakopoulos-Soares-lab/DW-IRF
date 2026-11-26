#!/usr/bin/env bash
set -euo pipefail

# Download T2T primate primary .2bit assemblies, derive chromosome sizes,
# filter to primary nuclear chromosomes, and write per-chromosome FASTAs for
# the existing DW-IRF chromosome-level TACC workflow.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXP_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$EXP_DIR/../.." && pwd)}"

MANIFEST="${MANIFEST:-$EXP_DIR/config/nonhuman_primate_primary_assemblies.tsv}"
DATA_ROOT="${DATA_ROOT:-$REPO_ROOT/data/t2t_primates_primary}"
METADATA_DIR="${METADATA_DIR:-$EXP_DIR/metadata}"
TWO_BIT_INFO="${TWO_BIT_INFO:-$(command -v twoBitInfo || true)}"
TWO_BIT_TO_FA="${TWO_BIT_TO_FA:-$(command -v twoBitToFa || command -v 2bitToFa || true)}"
PYTHON="${PYTHON:-python3}"
TWOBIT_EXTRACT="${TWOBIT_EXTRACT:-$SCRIPT_DIR/twobit_extract.py}"
SPECIES_FILTER="${SPECIES_FILTER:-}"

if [[ ( -z "$TWO_BIT_INFO" || ! -x "$TWO_BIT_INFO" ) && ! -s "$TWOBIT_EXTRACT" ]]; then
  echo "Missing twoBitInfo and fallback helper $TWOBIT_EXTRACT." >&2
  exit 2
fi
if [[ ( -z "$TWO_BIT_TO_FA" || ! -x "$TWO_BIT_TO_FA" ) && ! -s "$TWOBIT_EXTRACT" ]]; then
  echo "Missing twoBitToFa/2bitToFa and fallback helper $TWOBIT_EXTRACT." >&2
  exit 2
fi

twobit_info() {
  local twobit="$1"
  local sizes="$2"
  if [[ -n "$TWO_BIT_INFO" && -x "$TWO_BIT_INFO" ]]; then
    "$TWO_BIT_INFO" "$twobit" "$sizes"
  else
    "$PYTHON" "$TWOBIT_EXTRACT" sizes "$twobit" > "$sizes"
  fi
}

twobit_to_fa() {
  local twobit="$1"
  local chrom="$2"
  local out_fa="$3"
  if [[ -n "$TWO_BIT_TO_FA" && -x "$TWO_BIT_TO_FA" ]]; then
    "$TWO_BIT_TO_FA" "$twobit:$chrom" "$out_fa"
  else
    "$PYTHON" "$TWOBIT_EXTRACT" extract "$twobit" "$chrom" "$out_fa"
  fi
}

mkdir -p "$DATA_ROOT" "$METADATA_DIR"
all_chroms="$METADATA_DIR/nonhuman_primate_primary_chromosomes.all.tsv"
kept_chroms="$METADATA_DIR/nonhuman_primate_primary_chromosomes.nuclear.tsv"
qc_tsv="$METADATA_DIR/input_preparation_qc.tsv"
printf "species\tassembly_version\tsource\tchromosome\tchromosome_length\tinclude\texclude_reason\n" > "$all_chroms"
printf "species\tassembly_version\tsource\tchromosome\tchromosome_length\n" > "$kept_chroms"
printf "species\tassembly_version\ttwobit_path\ttwobit_bytes\tn_total_sequences\tn_primary_sequences\tn_kept_nuclear\tgenome_bp_nuclear\tstatus\n" > "$qc_tsv"

is_kept_chrom() {
  local chrom="$1"
  case "$chrom" in
    MT|chrM|M|chrMT|chrEBV|EBV|rDNA|*rDNA*|*random*|*unloc*|*alt*|*chrUn*|*_utig*) return 1 ;;
    *) return 0 ;;
  esac
}

tail -n +2 "$MANIFEST" | while IFS=$'\t' read -r species common_name assembly_version hub_genome source twobit_url primary_chrom_sizes_url note; do
  if [[ -n "$SPECIES_FILTER" && "$SPECIES_FILTER" != "$species" && "$SPECIES_FILTER" != "$assembly_version" ]]; then
    continue
  fi
  if [[ "$twobit_url" == *".dip."* || "$twobit_url" == *"_dip"* || "$twobit_url" == *"dip."* ]]; then
    echo "Refusing apparent diploid URL for $species: $twobit_url" >&2
    exit 2
  fi

  species_dir="$DATA_ROOT/$species"
  chrom_dir="$species_dir/chromosomes"
  mkdir -p "$chrom_dir"
  twobit="$species_dir/${assembly_version}.2bit"
  twobit_sizes="$species_dir/${assembly_version}.2bit.sizes"
  primary_sizes="$species_dir/${assembly_version}.primary.sizes"
  expected_sizes="$twobit_sizes"

  if [[ ! -s "$twobit" ]]; then
    echo "Downloading $species $assembly_version"
    curl -L --fail --retry 3 --retry-delay 5 "$twobit_url" -o "$twobit"
  fi
  twobit_info "$twobit" "$twobit_sizes"
  if [[ "$primary_chrom_sizes_url" != "derive_from_2bit" ]]; then
    if [[ ! -s "$primary_sizes" ]]; then
      curl -L --fail --retry 3 --retry-delay 5 "$primary_chrom_sizes_url" -o "$primary_sizes"
    fi
    if [[ ! -s "$primary_sizes" ]]; then
      echo "Primary chromosome-size file is empty for $species: $primary_chrom_sizes_url" >&2
      exit 2
    fi
    expected_sizes="$primary_sizes"
  fi

  n_total=0
  n_primary=0
  n_kept=0
  genome_bp=0
  while read -r chrom length; do
    [[ -n "$chrom" ]] || continue
    n_total=$((n_total + 1))
  done < "$twobit_sizes"

  while read -r chrom length; do
    [[ -n "$chrom" ]] || continue
    n_primary=$((n_primary + 1))
    include=0
    reason=""
    observed_length=$(awk -v c="$chrom" '$1 == c {print $2}' "$twobit_sizes")
    if [[ -z "$observed_length" ]]; then
      echo "Primary chromosome $chrom from $expected_sizes is missing in $twobit" >&2
      exit 2
    fi
    if [[ "$observed_length" != "$length" ]]; then
      echo "Length mismatch for $species $chrom: primary list=$length twoBit=$observed_length" >&2
      exit 2
    fi
    if is_kept_chrom "$chrom"; then
      include=1
      n_kept=$((n_kept + 1))
      genome_bp=$((genome_bp + length))
      printf "%s\t%s\t%s\t%s\t%s\n" "$species" "$assembly_version" "$twobit_url" "$chrom" "$length" >> "$kept_chroms"
      out_fa="$chrom_dir/${chrom}.fa"
      if [[ ! -s "$out_fa" ]]; then
        twobit_to_fa "$twobit" "$chrom" "$out_fa"
      fi
      printf "%s\t%s\t%s\t%s\t%s\t1\t.\n" "$species" "$assembly_version" "$twobit_url" "$chrom" "$length" >> "$all_chroms"
    else
      reason="auxiliary_or_nonprimary"
      printf "%s\t%s\t%s\t%s\t%s\t0\t%s\n" "$species" "$assembly_version" "$twobit_url" "$chrom" "$length" "$reason" >> "$all_chroms"
    fi
  done < "$expected_sizes"
  bytes=$(wc -c < "$twobit" | tr -d ' ')
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tok\n" "$species" "$assembly_version" "$twobit" "$bytes" "$n_total" "$n_primary" "$n_kept" "$genome_bp" >> "$qc_tsv"
done

echo "Wrote:"
echo "  $all_chroms"
echo "  $kept_chroms"
echo "  $qc_tsv"
