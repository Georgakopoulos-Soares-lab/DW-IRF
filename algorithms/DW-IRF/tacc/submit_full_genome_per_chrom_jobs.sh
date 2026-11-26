#!/usr/bin/env bash
set -euo pipefail

# Submit one independent Slurm job per chromosome for a DW-IRF full-genome mode.
# This keeps each D sweep on a full chromosome FASTA, but lets Slurm schedule
# chromosomes independently with shorter walltimes than the original all-chrom job.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$SCRIPT_DIR/../../.." && pwd)}"
MODE="${MODE:-${1:-}}"
source "$SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy

if [[ "$MODE" != "dup_cache_only" ]]; then
  echo "usage: MODE=dup_cache_only $0 [dup_cache_only]" >&2
  exit 2
fi

OUTPUT_BASE="${OUTPUT_BASE:-$DW_IRF_RUN_ROOT/full_genome_sweep_per_chrom}"
mkdir -p "$OUTPUT_BASE/$MODE/logs"
dwirf_assert_scratch_path "OUTPUT_BASE" "$OUTPUT_BASE"
dwirf_check_scratch_space "$OUTPUT_BASE"
dwirf_write_env_snapshot "$OUTPUT_BASE/$MODE/submission_environment_snapshot.txt"

ACCOUNT="${ACCOUNT:-}"
PARTITION="${PARTITION:-normal}"
CPUS_PER_TASK="${CPUS_PER_TASK:-56}"
MEMORY="${MEMORY:-0}"
RUN_PARALLELISM="${RUN_PARALLELISM:-$DW_IRF_MAX_CONCURRENT_D}"
if [[ "$RUN_PARALLELISM" -gt "$DW_IRF_MAX_CONCURRENT_D" ]]; then
  RUN_PARALLELISM="$DW_IRF_MAX_CONCURRENT_D"
fi
MAX_SUBMIT="${MAX_SUBMIT:-0}"
DRY_RUN="${DRY_RUN:-0}"
DW_IRF_DRY_RUN="${DW_IRF_DRY_RUN:-$DRY_RUN}"

# Order requested by the user: chrY and chrX first, then autosomes.
CHROMS="${CHROMS:-chrY chrX chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22}"

# Conservative per-chromosome walltimes. These are intentionally much smaller
# than 48h so jobs are easier for backfill/priority scheduling. They are
# still sized to reduce timeout risk based on chrY calibration and D-count scaling.
walltime_for_chrom() {
  case "$1" in
    chrY) echo "10:00:00" ;;
    *hsaY) echo "30:00:00" ;;
    chr21|chr22|*hsa21|*hsa22) echo "12:00:00" ;;
    chr18|chr19|chr20|*hsa17|*hsa18|*hsa19|*hsa20) echo "16:00:00" ;;
    chrX|*hsaX) echo "20:00:00" ;;
    chr13|chr14|chr15|chr16|chr17|*hsa13|*hsa14|*hsa15|*hsa16) echo "20:00:00" ;;
    chr1|chr2|chr3|chr4|chr5|chr6|chr7|chr8|chr9|chr10|chr11|chr12|*hsa1|*hsa2|*hsa3|*hsa4|*hsa5|*hsa6|*hsa7|*hsa8|*hsa9|*hsa10|*hsa11|*hsa12) echo "30:00:00" ;;
    *) echo "30:00:00" ;;
  esac
}

submit_count=0
submitted_tsv="$OUTPUT_BASE/$MODE/submitted_jobs.tsv"
printf "mode\tchrom\tjob_id\twalltime\toutput_dir\n" > "$submitted_tsv"

for CHROM in $CHROMS; do
  if [[ "$MAX_SUBMIT" != "0" && "$submit_count" -ge "$MAX_SUBMIT" ]]; then
    break
  fi
  WALLTIME="${WALLTIME_OVERRIDE:-$(walltime_for_chrom "$CHROM")}" 
  JOB_NAME="dw_${MODE}_${CHROM}"
  CHROM_OUTPUT="$OUTPUT_BASE/$MODE/$CHROM"
  mkdir -p "$CHROM_OUTPUT" "$OUTPUT_BASE/$MODE/logs"

  export_args=(
    ALL
    REPO_ROOT="$REPO_ROOT"
    TACC_SCRIPT_DIR="$SCRIPT_DIR"
    MODE="$MODE"
    FULL_FASTA="${FULL_FASTA:-$REPO_ROOT/data/t2t_hs1/hs1.fa.gz}"
    CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$REPO_ROOT/data/t2t_hs1/chromosomes}"
    CHROM_FASTA_SUFFIX="${CHROM_FASTA_SUFFIX:-.hs1.fa}"
    OUTPUT_BASE="$OUTPUT_BASE"
    DW_IRF_SCRATCH_ROOT="$DW_IRF_SCRATCH_ROOT"
    DW_IRF_RUN_GROUP="$DW_IRF_RUN_GROUP"
    DW_IRF_RUN_ROOT="$DW_IRF_RUN_ROOT"
    DW_IRF_MAX_CONCURRENT_D="$DW_IRF_MAX_CONCURRENT_D"
    DW_IRF_MIN_FREE_SCRATCH_GB="$DW_IRF_MIN_FREE_SCRATCH_GB"
    DW_IRF_DRY_RUN="$DW_IRF_DRY_RUN"
    DW_IRF_KEEP_BULKY_DIAGNOSTICS="$DW_IRF_KEEP_BULKY_DIAGNOSTICS"
    DW_IRF_VERBOSE_SHARED_CACHE_AUDIT="$DW_IRF_VERBOSE_SHARED_CACHE_AUDIT"
    DW_IRF_KEEP_RAW_STDOUT="$DW_IRF_KEEP_RAW_STDOUT"
    DW_IRF_KEEP_ALIGNIN_CANDIDATES="$DW_IRF_KEEP_ALIGNIN_CANDIDATES"
    DW_IRF_KEEP_ALIGNOUT_CALLS="$DW_IRF_KEEP_ALIGNOUT_CALLS"
    DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV="$DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV"
    DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV="$DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV"
    CHROMS="$CHROM"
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
    --output="$OUTPUT_BASE/$MODE/logs/slurm-%x-%j.out"
    --export="$export_joined"
    "$SCRIPT_DIR/run_full_genome_mode.sh"
  )
  if [[ -n "$ACCOUNT" ]]; then
    sbatch_args=(--account="$ACCOUNT" "${sbatch_args[@]}")
  fi

  echo "[$MODE $CHROM] walltime=$WALLTIME output=$CHROM_OUTPUT"
  echo "Command: sbatch ${sbatch_args[*]}"
  if [[ "$DRY_RUN" == "1" ]]; then
    job_id="DRY_RUN"
  else
    out=$(sbatch "${sbatch_args[@]}")
    echo "$out"
    job_id=$(awk '/Submitted batch job/ {print $NF}' <<<"$out" | tail -n 1)
    if [[ -z "$job_id" ]]; then
      echo "Could not parse sbatch job id from output above" >&2
      exit 3
    fi
  fi
  printf "%s\t%s\t%s\t%s\t%s\n" "$MODE" "$CHROM" "$job_id" "$WALLTIME" "$CHROM_OUTPUT" >> "$submitted_tsv"
  submit_count=$((submit_count+1))
done

echo "Submission manifest: $submitted_tsv"
