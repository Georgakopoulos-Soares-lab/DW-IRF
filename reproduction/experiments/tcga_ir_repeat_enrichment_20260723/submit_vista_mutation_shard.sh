#!/usr/bin/env bash
#SBATCH -J tcga_mut_ir
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 08:00:00

set -euo pipefail

REPO="${REPO:-${DWIRF_REPO_ROOT:-$PWD}}"
EXP="$REPO/experiments/tcga_ir_repeat_enrichment_20260723"
OUT="${OUT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_ir_repeat_enrichment_20260723}"
TCGA_DIR="${TCGA_DIR:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/input/tcga_combined_variants_hg38}"
SHARD_COUNT="${SHARD_COUNT:-8}"

mkdir -p "$EXP/logs" "$OUT/mutation_shards"
cd "$REPO"

python3 "$EXP/tcga_ir_repeat_enrichment.py" mutation-shard \
  --out-dir "$OUT" \
  --tcga-dir "$TCGA_DIR" \
  --hs1-sizes "$REPO/data/t2t_hs1/hs1.chrom.sizes.txt" \
  --hg38-sizes "$REPO/data/hg38/hg38.chrom.sizes" \
  --hs1-ir-bed "$REPO/experiments/t2t_ir_arm_enrichment_20260719/results/t2t_chm13_long_ir.ir_arms.merged.bed" \
  --liftover "$REPO/tools/ucsc/liftOver" \
  --bigbedtobed "$REPO/tools/ucsc/bigBedToBed" \
  --hs1-to-hg38-chain "$REPO/data/liftover/hs1ToHg38.over.chain.gz" \
  --shard-count "$SHARD_COUNT" \
  --shard-index "${SLURM_ARRAY_TASK_ID:-0}" \
  --bin-size 1000000
