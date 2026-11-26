#!/usr/bin/env bash
set -euo pipefail

# Submit chromosome-scoped D-batch arrays. This keeps each D run on the full
# chromosome FASTA, but splits the D values across short Slurm array tasks.
# The original long queued jobs can be left alone. By default this writes noisy
# per-D outputs to scratch; copy compact post-processed results back to /work
# only after collection.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$SCRIPT_DIR/../../.." && pwd)}"
source "$SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy
OUTPUT_BASE="${OUTPUT_BASE:-$DW_IRF_RUN_ROOT/full_genome_sweep_chrom_arrays}"
FULL_FASTA="${FULL_FASTA:-$REPO_ROOT/data/t2t_hs1/hs1.fa.gz}"
CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$REPO_ROOT/data/t2t_hs1/chromosomes}"

MODES="${MODES:-dup_cache_only}"
CHROMS="${CHROMS:-chrY chrX chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22}"

ACCOUNT="${ACCOUNT:-}"
PARTITION="${PARTITION:-normal}"
CPUS_PER_TASK="${CPUS_PER_TASK:-56}"
MEMORY="${MEMORY:-0}"
RUN_PARALLELISM="${RUN_PARALLELISM:-$DW_IRF_MAX_CONCURRENT_D}"
MAX_ARRAY_RUNNING="${MAX_ARRAY_RUNNING:-4}"
ARRAY_WALLTIME="${ARRAY_WALLTIME:-04:00:00}"
COLLECT_WALLTIME="${COLLECT_WALLTIME:-02:00:00}"
NUM_BATCHES="${NUM_BATCHES:-128}"
D_STEP="${D_STEP:-2000}"
W="${W:-1200}"
INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${TUPLE_INDEX:-3}"
MIN_REPORT_ARM="${MIN_REPORT_ARM:-1000}"
PYTHON="${PYTHON:-python3}"
DRY_RUN="${DRY_RUN:-0}"
DW_IRF_DRY_RUN="${DW_IRF_DRY_RUN:-$DRY_RUN}"

dwirf_assert_scratch_path "OUTPUT_BASE" "$OUTPUT_BASE"
dwirf_check_scratch_space "$OUTPUT_BASE"

mkdir -p "$OUTPUT_BASE"
dwirf_write_env_snapshot "$OUTPUT_BASE/submission_environment_snapshot.txt"
manifest="$OUTPUT_BASE/submitted_chrom_array_jobs.tsv"
printf "mode\tchrom\tarray_job_id\tcollector_job_id\tnum_batches\tarray_walltime\tcollector_walltime\toutput_dir\n" > "$manifest"

cd "$REPO_ROOT"

for MODE in $MODES; do
  for CHROM in $CHROMS; do
    chrom_dir="$OUTPUT_BASE/$MODE/$CHROM"
    batch_dir="$chrom_dir/d_batches_step${D_STEP}"
    d_values="$chrom_dir/d_values_step${D_STEP}.txt"
    chrom_fasta="$CHROM_FASTA_DIR/${CHROM}.hs1.fa"
    mkdir -p "$chrom_dir/logs" "$CHROM_FASTA_DIR"

    if [[ ! -s "$chrom_fasta" ]]; then
      "$PYTHON" "$SCRIPT_DIR/extract_chrom_fasta.py" --source "$FULL_FASTA" --chrom "$CHROM" --out "$chrom_fasta" | tee "$chrom_dir/logs/extract_${CHROM}.log"
    fi

    "$PYTHON" "$SCRIPT_DIR/generate_d_values.py" --fasta "$chrom_fasta" --chrom "$CHROM" --out "$d_values" --out-dir "$chrom_dir" --d-step "$D_STEP" --w "$W" --interval-size "$INTERVAL_SIZE" > "$chrom_dir/logs/generate_d_values.log"
    rm -rf "$batch_dir"
    "$PYTHON" "$SCRIPT_DIR/make_d_batches.py" --d-values "$d_values" --out-dir "$batch_dir" --num-batches "$NUM_BATCHES" > "$chrom_dir/logs/make_d_batches.log"

    n_batches=$(find "$batch_dir" -name 'batch_*.txt' -size +0c | wc -l | tr -d ' ')
    if [[ "$n_batches" == "0" ]]; then
      echo "No non-empty batches for $MODE $CHROM" >&2
      continue
    fi
    array_max=$((n_batches - 1))

    common_export=(
      ALL
      REPO_ROOT="$REPO_ROOT"
      TACC_SCRIPT_DIR="$SCRIPT_DIR"
      MODE="$MODE"
      CHROM="$CHROM"
      OUTPUT_BASE="$OUTPUT_BASE"
      CHROM_FASTA_DIR="$CHROM_FASTA_DIR"
      RUN_PARALLELISM="$RUN_PARALLELISM"
      W="$W"
      INTERVAL_SIZE="$INTERVAL_SIZE"
      TUPLE_INDEX="$TUPLE_INDEX"
      MIN_REPORT_ARM="$MIN_REPORT_ARM"
      PYTHON="$PYTHON"
      TIMEOUT_SECONDS="${TIMEOUT_SECONDS:-0}"
      DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER="${DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER:-1}"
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
    )
    common_export_joined=$(IFS=,; echo "${common_export[*]}")

    array_wrapper="$chrom_dir/run_array_task.sh"
    cat > "$array_wrapper" <<EOF
#!/usr/bin/env bash
set -euo pipefail
batch_file="$batch_dir/\$(printf 'batch_%03d.txt' "\${SLURM_ARRAY_TASK_ID}")"
if [[ ! -s "\$batch_file" ]]; then
  echo "empty or missing batch: \$batch_file"
  exit 0
fi
export BATCH_FILE="\$batch_file"
exec "$SCRIPT_DIR/run_chrom_d_batch.sh"
EOF
    chmod +x "$array_wrapper"

    sbatch_array=(
      --job-name="dw_${MODE}_${CHROM}"
      --nodes=1
      --ntasks=1
      --cpus-per-task="$CPUS_PER_TASK"
      --mem="$MEMORY"
      --time="$ARRAY_WALLTIME"
      --partition="$PARTITION"
      --array="0-${array_max}%${MAX_ARRAY_RUNNING}"
      --output="$chrom_dir/logs/slurm-array-%A_%a.out"
      --export="$common_export_joined"
      "$array_wrapper"
    )
    if [[ -n "$ACCOUNT" ]]; then
      sbatch_array=(--account="$ACCOUNT" "${sbatch_array[@]}")
    fi

    if [[ "$DRY_RUN" == "1" ]]; then
      array_job_id="DRY_RUN"
      collector_job_id="DRY_RUN"
      echo "DRY RUN array: sbatch ${sbatch_array[*]}"
    else
      array_out=$(sbatch "${sbatch_array[@]}")
      echo "$array_out"
      array_job_id=$(awk '/Submitted batch job/ {id=$NF} END {print id}' <<<"$array_out")

      collect_export=(
        ALL
        REPO_ROOT="$REPO_ROOT"
        TACC_SCRIPT_DIR="$SCRIPT_DIR"
        MODE="$MODE"
        CHROM="$CHROM"
        OUTPUT_BASE="$OUTPUT_BASE"
        DW_IRF_SCRATCH_ROOT="$DW_IRF_SCRATCH_ROOT"
        DW_IRF_RUN_GROUP="$DW_IRF_RUN_GROUP"
        DW_IRF_RUN_ROOT="$DW_IRF_RUN_ROOT"
        D_VALUES="$d_values"
        MIN_REPORT_ARM="$MIN_REPORT_ARM"
        PYTHON="$PYTHON"
      )
      collect_export_joined=$(IFS=,; echo "${collect_export[*]}")
      sbatch_collect=(
        --job-name="dw_collect_${MODE}_${CHROM}"
        --nodes=1
        --ntasks=1
        --cpus-per-task=4
        --mem=0
        --time="$COLLECT_WALLTIME"
        --partition="$PARTITION"
        --dependency="afterok:$array_job_id"
        --output="$chrom_dir/logs/slurm-collect-%j.out"
        --export="$collect_export_joined"
        "$SCRIPT_DIR/collect_chrom_sweep.sh"
      )
      if [[ -n "$ACCOUNT" ]]; then
        sbatch_collect=(--account="$ACCOUNT" "${sbatch_collect[@]}")
      fi
      collect_out=$(sbatch "${sbatch_collect[@]}")
      echo "$collect_out"
      collector_job_id=$(awk '/Submitted batch job/ {id=$NF} END {print id}' <<<"$collect_out")
    fi

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "$MODE" "$CHROM" "$array_job_id" "$collector_job_id" "$n_batches" "$ARRAY_WALLTIME" "$COLLECT_WALLTIME" "$chrom_dir" >> "$manifest"
  done
done

echo "Submission manifest: $manifest"
