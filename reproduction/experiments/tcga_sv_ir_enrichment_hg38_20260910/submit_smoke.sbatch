#!/bin/bash
#SBATCH -J sv_ir_smoke
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 06:00:00

set -euo pipefail

EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_sv_ir_enrichment_hg38_20260910}"
SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_sv_ir_enrichment_hg38_20260910/scripts}"
IR_ROOT="${IR_ROOT:-${DWIRF_WORK_ROOT:-$PWD/results}/full_genome_sweep_hg38_p32_20260730}"
OUT="$EXP/smoke"
mkdir -p "$OUT"

"$SCRIPT_DIR/sv_ir_broad" \
  --events "$EXP/derived/events.tsv" \
  --callsets "$EXP/derived/callsets.tsv" \
  --union-dir "$EXP/derived/ir_union" \
  --chrom-sizes "$EXP/metadata/hg38.chrom.sizes.tsv" \
  --out "$OUT/broad.a.tsv" \
  --file-observed-out "$OUT/broad.file.a.tsv" \
  --iteration-start 1 \
  --iteration-end 2 \
  --seed-base 20260910 \
  --observed

"$SCRIPT_DIR/sv_ir_broad" \
  --events "$EXP/derived/events.tsv" \
  --callsets "$EXP/derived/callsets.tsv" \
  --union-dir "$EXP/derived/ir_union" \
  --chrom-sizes "$EXP/metadata/hg38.chrom.sizes.tsv" \
  --out "$OUT/broad.b.tsv" \
  --file-observed-out "$OUT/broad.file.b.tsv" \
  --iteration-start 1 \
  --iteration-end 2 \
  --seed-base 20260910 \
  --observed

"$SCRIPT_DIR/sv_ir_paired" \
  --events "$EXP/derived/intrachrom/chr1.events.tsv" \
  --callsets "$EXP/derived/callsets.tsv" \
  --ir-root "$IR_ROOT" \
  --chrom-sizes "$EXP/metadata/hg38.chrom.sizes.tsv" \
  --chrom chr1 \
  --stats-out "$OUT/paired.chr1.a.tsv" \
  --d-out "$OUT/paired.chr1.d.a.tsv" \
  --mapping-out "$OUT/paired.chr1.mapping.a.tsv" \
  --file-observed-out "$OUT/paired.chr1.file.a.tsv" \
  --iteration-start 1 \
  --iteration-end 2 \
  --pairing-start 1 \
  --pairing-end 2 \
  --seed-base 20260910 \
  --observed

"$SCRIPT_DIR/sv_ir_paired" \
  --events "$EXP/derived/intrachrom/chr1.events.tsv" \
  --callsets "$EXP/derived/callsets.tsv" \
  --ir-root "$IR_ROOT" \
  --chrom-sizes "$EXP/metadata/hg38.chrom.sizes.tsv" \
  --chrom chr1 \
  --stats-out "$OUT/paired.chr1.b.tsv" \
  --d-out "$OUT/paired.chr1.d.b.tsv" \
  --mapping-out "$OUT/paired.chr1.mapping.b.tsv" \
  --file-observed-out "$OUT/paired.chr1.file.b.tsv" \
  --iteration-start 1 \
  --iteration-end 2 \
  --pairing-start 1 \
  --pairing-end 2 \
  --seed-base 20260910 \
  --observed

python3 "$SCRIPT_DIR/validate_smoke.py" \
  --events "$EXP/derived/events.tsv" \
  --broad-a "$OUT/broad.a.tsv" \
  --broad-b "$OUT/broad.b.tsv" \
  --paired-a "$OUT/paired.chr1.a.tsv" \
  --paired-b "$OUT/paired.chr1.b.tsv" \
  --d-a "$OUT/paired.chr1.d.a.tsv" \
  --d-b "$OUT/paired.chr1.d.b.tsv" \
  --out "$OUT/validation.tsv"
