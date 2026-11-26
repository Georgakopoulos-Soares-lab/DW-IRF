#!/bin/bash
#SBATCH -J sv_ir_pair
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 12:00:00
#SBATCH --array=0-9%10

set -euo pipefail

CHROMS=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
EXP="${EXP:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_sv_ir_enrichment_hg38_20260910}"
SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_WORK_ROOT:-$PWD/results}/tcga_sv_ir_enrichment_hg38_20260910/scripts}"
IR_ROOT="${IR_ROOT:-${DWIRF_WORK_ROOT:-$PWD/results}/full_genome_sweep_hg38_p32_20260730}"
SEED_BASE="${SEED_BASE:-20260910}"
OUT="$EXP/results/raw/paired"
mkdir -p "$OUT"

TASK="$SLURM_ARRAY_TASK_ID"
BLOCK="$TASK"
START=$(( BLOCK * 100 + 1 ))
END=$(( START + 99 ))

for CHROM_INDEX in "${!CHROMS[@]}"; do
  CHROM="${CHROMS[$CHROM_INDEX]}"
  PREFIX="$OUT/circular.${CHROM}.${START}_${END}"
  EXTRA=(--iteration-start "$START" --iteration-end "$END")
  if [[ "$BLOCK" -eq 0 ]]; then
    EXTRA+=(--observed --mapping-out "$OUT/observed.$CHROM.mapping.tsv" --file-observed-out "$OUT/observed.$CHROM.file.tsv")
  fi

  "$SCRIPT_DIR/sv_ir_paired" \
    --events "$EXP/derived/intrachrom/$CHROM.events.tsv" \
    --callsets "$EXP/derived/callsets.tsv" \
    --ir-root "$IR_ROOT" \
    --chrom-sizes "$EXP/metadata/hg38.chrom.sizes.tsv" \
    --chrom "$CHROM" \
    --stats-out "$PREFIX.stats.tsv" \
    --d-out "$PREFIX.d.tsv" \
    --seed-base "$SEED_BASE" \
    "${EXTRA[@]}"
  gzip -f "$PREFIX.d.tsv"
done
