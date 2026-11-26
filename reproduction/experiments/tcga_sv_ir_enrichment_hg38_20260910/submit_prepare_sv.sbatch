#!/bin/bash
#SBATCH -J sv_ir_prepare
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 04:00:00

set -euo pipefail

EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_sv_ir_enrichment_hg38_20260910}"
WORK_ROOT="${WORK_ROOT:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_sv_ir_enrichment_hg38_20260910}"
SCRIPT_DIR="$WORK_ROOT/scripts"
SV_DIR="$EXP/input/tcga_svs"
MANIFEST="$WORK_ROOT/input_metadata/gdc_manifest.2026-09-03.145440.txt"
SAMPLE_SHEET="$WORK_ROOT/input_metadata/gdc_sample_sheet.2026-09-03.tsv"

mkdir -p "$EXP/derived" "$EXP/metadata" "$EXP/results" "$EXP/logs"
cp "$WORK_ROOT/reference/hg38.chrom.sizes.tsv" "$EXP/metadata/hg38.chrom.sizes.tsv"

python3 "$SCRIPT_DIR/prepare_sv_inputs.py" \
  --sv-dir "$SV_DIR" \
  --manifest "$MANIFEST" \
  --sample-sheet "$SAMPLE_SHEET" \
  --out-dir "$EXP" \
  --expected-files 6636 \
  --expected-tumors 5387

test "$(find "$SV_DIR" -type f -name '*.bedpe' | wc -l)" -eq 6636
test "$(tail -n +2 "$EXP/derived/callsets.tsv" | wc -l)" -eq 6636
test -s "$EXP/derived/events.tsv"
test -s "$EXP/metadata/prepare_summary.json"

du -sh "$SV_DIR" "$EXP/derived"
wc -l "$EXP/derived/events.tsv" "$EXP/derived/callsets.tsv"
