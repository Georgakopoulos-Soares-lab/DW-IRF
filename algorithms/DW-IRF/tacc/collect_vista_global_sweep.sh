#!/usr/bin/env bash
set -euo pipefail

CHROMS="${CHROMS:-chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY}"
for CHROM in $CHROMS; do
  export CHROM
  export D_VALUES="$OUTPUT_BASE/$MODE/$CHROM/d_values_step${D_STEP}.txt"
  "$TACC_SCRIPT_DIR/collect_chrom_sweep.sh"
done
