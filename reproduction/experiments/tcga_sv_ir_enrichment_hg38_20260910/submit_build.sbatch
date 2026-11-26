#!/bin/bash
#SBATCH -J sv_ir_build
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 00:20:00

set -euo pipefail

WORK_ROOT="${WORK_ROOT:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_sv_ir_enrichment_hg38_20260910}"
SCRIPT_DIR="$WORK_ROOT/scripts"
IR_ROOT="${IR_ROOT:-${DWIRF_WORK_ROOT:-$PWD/results}/full_genome_sweep_hg38_p32_20260730}"
CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)

mkdir -p "$WORK_ROOT/reference"
g++ -std=c++17 -O3 -DNDEBUG "$SCRIPT_DIR/prepare_ir_union.cpp" -o "$SCRIPT_DIR/prepare_ir_union"
g++ -std=c++17 -O3 -DNDEBUG "$SCRIPT_DIR/sv_ir_broad.cpp" -o "$SCRIPT_DIR/sv_ir_broad"
g++ -std=c++17 -O3 -DNDEBUG "$SCRIPT_DIR/sv_ir_paired.cpp" -o "$SCRIPT_DIR/sv_ir_paired"

SIZES="$WORK_ROOT/reference/hg38.chrom.sizes.tsv"
: > "$SIZES"
for chrom in "${CHROMS[@]}"; do
  fai="$IR_ROOT/chromosomes/$chrom.hs1.fa.fai"
  test -n "$fai"
  awk -v chrom="$chrom" 'BEGIN{OFS="\t"} $1==chrom {print $1,$2}' "$fai" >> "$SIZES"
done
test "$(wc -l < "$SIZES")" -eq 24

test -x "$SCRIPT_DIR/prepare_ir_union" -a -x "$SCRIPT_DIR/sv_ir_broad" -a -x "$SCRIPT_DIR/sv_ir_paired"
ls -lh "$SCRIPT_DIR/prepare_ir_union" "$SCRIPT_DIR/sv_ir_broad" "$SCRIPT_DIR/sv_ir_paired" "$SIZES"
