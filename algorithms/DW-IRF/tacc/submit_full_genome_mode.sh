#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$SCRIPT_DIR/../../.." && pwd)}"
MODE="${MODE:-${1:-}}"
source "$SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy

if [[ "$MODE" != "dup_cache_only" ]]; then
  echo "usage: MODE=dup_cache_only $0 [dup_cache_only]" >&2
  exit 2
fi

OUTPUT_BASE="${OUTPUT_BASE:-$DW_IRF_RUN_ROOT/full_genome_sweep}"
mkdir -p "$OUTPUT_BASE/$MODE/logs"
dwirf_assert_scratch_path "OUTPUT_BASE" "$OUTPUT_BASE"
dwirf_check_scratch_space "$OUTPUT_BASE"
dwirf_write_env_snapshot "$OUTPUT_BASE/$MODE/submission_environment_snapshot.txt"

ACCOUNT="${ACCOUNT:-}"
PARTITION="${PARTITION:-normal}"
WALLTIME="${WALLTIME:-48:00:00}"
CPUS_PER_TASK="${CPUS_PER_TASK:-56}"
MEMORY="${MEMORY:-0}"
RUN_PARALLELISM="${RUN_PARALLELISM:-$DW_IRF_MAX_CONCURRENT_D}"
if [[ "$RUN_PARALLELISM" -gt "$DW_IRF_MAX_CONCURRENT_D" ]]; then
  RUN_PARALLELISM="$DW_IRF_MAX_CONCURRENT_D"
fi
JOB_NAME="dw_irf_${MODE}_genome"

export_args=(
  ALL
  REPO_ROOT="$REPO_ROOT"
  TACC_SCRIPT_DIR="$SCRIPT_DIR"
  MODE="$MODE"
  FULL_FASTA="${FULL_FASTA:-$REPO_ROOT/data/t2t_hs1/hs1.fa.gz}"
  CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$REPO_ROOT/data/t2t_hs1/chromosomes}"
  OUTPUT_BASE="$OUTPUT_BASE"
  DW_IRF_SCRATCH_ROOT="$DW_IRF_SCRATCH_ROOT"
  DW_IRF_RUN_GROUP="$DW_IRF_RUN_GROUP"
  DW_IRF_RUN_ROOT="$DW_IRF_RUN_ROOT"
  DW_IRF_MAX_CONCURRENT_D="$DW_IRF_MAX_CONCURRENT_D"
  DW_IRF_MIN_FREE_SCRATCH_GB="$DW_IRF_MIN_FREE_SCRATCH_GB"
  DW_IRF_DRY_RUN="${DW_IRF_DRY_RUN:-0}"
  DW_IRF_KEEP_BULKY_DIAGNOSTICS="$DW_IRF_KEEP_BULKY_DIAGNOSTICS"
  DW_IRF_VERBOSE_SHARED_CACHE_AUDIT="$DW_IRF_VERBOSE_SHARED_CACHE_AUDIT"
  DW_IRF_KEEP_RAW_STDOUT="$DW_IRF_KEEP_RAW_STDOUT"
  DW_IRF_KEEP_ALIGNIN_CANDIDATES="$DW_IRF_KEEP_ALIGNIN_CANDIDATES"
  DW_IRF_KEEP_ALIGNOUT_CALLS="$DW_IRF_KEEP_ALIGNOUT_CALLS"
  DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV="$DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV"
  DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV="$DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV"
  CHROMS="${CHROMS:-chrY chrX chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22}"
  D_STEP="${D_STEP:-2000}"
  NUM_BATCHES="${NUM_BATCHES:-256}"
  RUN_PARALLELISM="$RUN_PARALLELISM"
  W="${W:-1200}"
  INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
  TUPLE_INDEX="${TUPLE_INDEX:-3}"
  MIN_REPORT_ARM="${MIN_REPORT_ARM:-1000}"
  PYTHON="${PYTHON:-python3}"
  TIMEOUT_SECONDS="${TIMEOUT_SECONDS:-0}"
)

export_joined=$(IFS=,; echo "${export_args[*]}")
sbatch_args=(
  --job-name="$JOB_NAME"
  --nodes=1
  --ntasks=1
  --cpus-per-task="$CPUS_PER_TASK"
  --mem="$MEMORY"
  --time="$WALLTIME"
  --partition="$PARTITION"
  --output="$OUTPUT_BASE/$MODE/logs/slurm-%j.out"
  --export="$export_joined"
  "$SCRIPT_DIR/run_full_genome_mode.sh"
)
if [[ -n "$ACCOUNT" ]]; then
  sbatch_args=(--account="$ACCOUNT" "${sbatch_args[@]}")
fi

echo "Submitting full-genome DW-IRF mode: $MODE"
echo "Chromosomes: ${CHROMS:-chrY chrX chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22}"
echo "Output: $OUTPUT_BASE/$MODE"
echo "Command: sbatch ${sbatch_args[*]}"
if [[ "${DW_IRF_DRY_RUN:-0}" == "1" ]]; then
  exit 0
fi
exec sbatch "${sbatch_args[@]}"
