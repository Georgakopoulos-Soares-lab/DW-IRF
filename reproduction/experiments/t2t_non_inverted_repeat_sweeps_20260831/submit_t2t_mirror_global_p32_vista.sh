#!/usr/bin/env bash
set -euo pipefail

# Single Slurm job with an internal manifest queue for T2T mirror repeats.
# This avoids submitting one array per chromosome while retaining the p32
# production layout used by the hg38 full-genome sweep.

SCRIPT_DIR="${SCRIPT_DIR:-${DWIRF_SOFTWARE_ROOT:-${DWIRF_REPO_ROOT:-$PWD}/..}/algorithms/DW-IRF/tacc}"
REPO_ROOT="${REPO_ROOT:-${DWIRF_REPO_ROOT:-$PWD}}"
REPEAT_TYPE="mirror"
REPEAT_TYPE_FLAG="-mr"
source "$SCRIPT_DIR/tacc_safety.sh"

export DW_IRF_SCRATCH_ROOT="${DW_IRF_SCRATCH_ROOT:-${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}}"
export DW_IRF_RUN_GROUP="${DW_IRF_RUN_GROUP:-experiments/t2t_${REPEAT_TYPE}_repeat_full_genome_arm1k_20260831}"
export DW_IRF_RUN_ROOT="$DW_IRF_SCRATCH_ROOT/$DW_IRF_RUN_GROUP"
export DW_IRF_COPY_COMPACT_TO_WORK=0
export DW_IRF_KEEP_BULKY_DIAGNOSTICS=0
export DW_IRF_VERBOSE_SHARED_CACHE_AUDIT=0
export DW_IRF_KEEP_RAW_STDOUT=0
export DW_IRF_KEEP_ALIGNIN_CANDIDATES=0
export DW_IRF_KEEP_ALIGNOUT_CALLS=0
export DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV=0
export DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV=0
export DW_IRF_LOG_TAIL_LINES=5000
export DW_IRF_MAX_LOG_MB=25
export DW_IRF_MIN_FREE_SCRATCH_GB="${DW_IRF_MIN_FREE_SCRATCH_GB:-200}"
export DW_IRF_MAX_CONCURRENT_D="${DW_IRF_MAX_CONCURRENT_D:-32}"
export DW_IRF_DRY_RUN="${DW_IRF_DRY_RUN:-0}"

dwirf_init_scratch_policy

OUTPUT_BASE="$DW_IRF_RUN_ROOT"
CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$REPO_ROOT/data/t2t_hs1/chromosomes}"
FULL_FASTA="${FULL_FASTA:-$REPO_ROOT/data/t2t_hs1/hs1.fa.gz}"
PREP_DIR="$OUTPUT_BASE/production_plan"
MODE="$REPEAT_TYPE"
D_STEP="${D_STEP:-2000}"
VALUES_PER_TASK="${VALUES_PER_TASK:-192}"
RUN_PARALLELISM="${RUN_PARALLELISM:-32}"
NODES="${NODES:-40}"
WALLTIME="${WALLTIME:-48:00:00}"
ACCOUNT="${ACCOUNT:-${SBATCH_ACCOUNT:?Set SBATCH_ACCOUNT or ACCOUNT}}"
PARTITION="${PARTITION:-gh}"
CHROMS="${CHROMS:-chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY}"

if [[ -e "$OUTPUT_BASE/submission.json" ]]; then
  echo "Refusing to resubmit existing $REPEAT_TYPE sweep with submission.json: $OUTPUT_BASE" >&2
  exit 2
fi

dwirf_assert_scratch_path OUTPUT_BASE "$OUTPUT_BASE"
dwirf_check_scratch_space "$OUTPUT_BASE"
mkdir -p "$OUTPUT_BASE/logs" "$PREP_DIR/d_batches"
dwirf_write_env_snapshot "$OUTPUT_BASE/submission_environment_snapshot.txt"

cd "$REPO_ROOT"

for CHROM in $CHROMS; do
  chrom_fasta="$CHROM_FASTA_DIR/${CHROM}.hs1.fa"
  mkdir -p "$OUTPUT_BASE/$MODE/$CHROM/logs"
  if [[ ! -s "$chrom_fasta" ]]; then
    python3 "$SCRIPT_DIR/extract_chrom_fasta.py" --source "$FULL_FASTA" --chrom "$CHROM" --out "$chrom_fasta" > "$OUTPUT_BASE/$MODE/$CHROM/logs/extract_${CHROM}.log"
  fi
  python3 "$SCRIPT_DIR/generate_d_values.py" \
    --fasta "$chrom_fasta" \
    --chrom "$CHROM" \
    --out "$OUTPUT_BASE/$MODE/$CHROM/d_values_step${D_STEP}.txt" \
    --out-dir "$OUTPUT_BASE/$MODE/$CHROM" \
    --d-step "$D_STEP" \
    --w 1200 \
    --interval-size 1200 > "$OUTPUT_BASE/$MODE/$CHROM/logs/generate_d_values.log"
done

python3 - "$OUTPUT_BASE" "$PREP_DIR" "$MODE" "$VALUES_PER_TASK" $CHROMS <<'PY'
import sys
from pathlib import Path

output = Path(sys.argv[1])
prep = Path(sys.argv[2])
mode = sys.argv[3]
values_per_task = int(sys.argv[4])
chroms = sys.argv[5:]
rows = []
est = []
for chrom in chroms:
    d_path = output / mode / chrom / "d_values_step2000.txt"
    ds = [int(x) for x in d_path.read_text().splitlines() if x.strip() and not x.startswith("#")]
    batch_dir = prep / "d_batches" / chrom
    batch_dir.mkdir(parents=True, exist_ok=True)
    n_batches = 0
    for i in range(0, len(ds), values_per_task):
        chunk = ds[i:i + values_per_task]
        path = batch_dir / f"batch_{n_batches:05d}.txt"
        path.write_text("".join(f"{d}\n" for d in chunk))
        rows.append((len(rows), chrom, n_batches, str(path), len(chunk), chunk[0], chunk[-1]))
        n_batches += 1
    est.append((chrom, len(ds), n_batches, values_per_task))
manifest = prep / "global_task_manifest.tsv"
with manifest.open("w") as fh:
    fh.write("task_id\tchrom\tbatch_index\tbatch_file\tn_d_values\tmin_D\tmax_D\n")
    for row in rows:
        fh.write("\t".join(map(str, row)) + "\n")
est_path = prep / "per_chrom_task_plan.tsv"
with est_path.open("w") as fh:
    fh.write("chrom\texpected_d_values\tn_tasks\tvalues_per_task\n")
    for row in est:
        fh.write("\t".join(map(str, row)) + "\n")
print(f"manifest={manifest}")
print(f"tasks={len(rows)}")
print(f"plan={est_path}")
PY

make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" clean
make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" CC=/usr/bin/gcc CFLAGS=-O2 LDFLAGS=-lm dw_irf
python3 -m py_compile "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/run_dw_irf.py" "$SCRIPT_DIR"/*.py

MANIFEST="$PREP_DIR/global_task_manifest.tsv"
task_count=$(( $(wc -l < "$MANIFEST") - 1 ))
if (( task_count < 1 )); then
  echo "Empty manifest" >&2
  exit 2
fi

TASK_RUNNER="$OUTPUT_BASE/run_manifest_task.sh"
cat > "$TASK_RUNNER" <<'RUNNER'
#!/usr/bin/env bash
set -euo pipefail
TASK_ID="${1:?task id required}"
row=$(awk -F '\t' -v target="$TASK_ID" 'NR > 1 && $1 == target {print; exit}' "$MANIFEST")
if [[ -z "$row" ]]; then
  echo "No manifest row for global task $TASK_ID" >&2
  exit 2
fi
IFS=$'\t' read -r _ CHROM _ BATCH_FILE _ _ _ <<< "$row"
export CHROM BATCH_FILE BUILD_FIRST=0
export SLURM_ARRAY_TASK_ID="$TASK_ID"
exec "$TACC_SCRIPT_DIR/run_chrom_d_batch.sh"
RUNNER
chmod +x "$TASK_RUNNER"

DRIVER="$OUTPUT_BASE/run_multinode_driver.sh"
cat > "$DRIVER" <<DRIVER
#!/usr/bin/env bash
#SBATCH --job-name=dw_t2t_${REPEAT_TYPE}_p32
#SBATCH --partition=$PARTITION
#SBATCH --nodes=$NODES
#SBATCH --ntasks=$NODES
#SBATCH --cpus-per-task=56
#SBATCH --mem=0
#SBATCH --time=$WALLTIME
set -euo pipefail

: "\${MANIFEST:?}"
: "\${TASK_RUNNER:?}"
: "\${OUTPUT_BASE:?}"
: "\${TACC_SCRIPT_DIR:?}"
: "\${REPO_ROOT:?}"
MAX_PARALLEL="\${SLURM_NTASKS:-20}"
mkdir -p "\$OUTPUT_BASE/logs"
status_log="\$OUTPUT_BASE/logs/multinode_driver_status.tsv"
printf 'task_id\tpid\tstatus\n' > "\$status_log"

mapfile -t TASK_IDS < <(awk -F '\t' 'NR > 1 {print \$1}' "\$MANIFEST")
active=0
failures=0
pids=()
ids=()

reap_one() {
  local i pid id rc
  for i in "\${!pids[@]}"; do
    pid="\${pids[\$i]}"
    id="\${ids[\$i]}"
    if ! kill -0 "\$pid" 2>/dev/null; then
      if wait "\$pid"; then rc=0; else rc=\$?; fi
      printf '%s\t%s\t%s\n' "\$id" "\$pid" "\$rc" >> "\$status_log"
      if (( rc != 0 )); then
        failures=\$((failures + 1))
      else
        rm -f "\$OUTPUT_BASE/logs/manifest-task-\${id}.out" 2>/dev/null || true
      fi
      unset 'pids[i]' 'ids[i]'
      pids=("\${pids[@]}")
      ids=("\${ids[@]}")
      active=\$((active - 1))
      return 0
    fi
  done
  sleep 5
}

for task_id in "\${TASK_IDS[@]}"; do
  while (( active >= MAX_PARALLEL )); do reap_one; done
  log="\$OUTPUT_BASE/logs/manifest-task-\${task_id}.out"
  srun --exclusive -N1 -n1 -c56 --cpu-bind=cores "\$TASK_RUNNER" "\$task_id" > "\$log" 2>&1 &
  pids+=("\$!")
  ids+=("\$task_id")
  active=\$((active + 1))
done

while (( active > 0 )); do reap_one; done

if (( failures != 0 )); then
  echo "DW-IRF multinode driver saw \$failures failed manifest tasks" >&2
  exit 1
fi

for CHROM in $CHROMS; do
  export CHROM
  export D_VALUES="\$OUTPUT_BASE/$MODE/\$CHROM/d_values_step${D_STEP}.txt"
  "\$TACC_SCRIPT_DIR/collect_chrom_sweep.sh"
done
DRIVER
chmod +x "$DRIVER"

exports="ALL,REPO_ROOT=$REPO_ROOT,TACC_SCRIPT_DIR=$SCRIPT_DIR,MANIFEST=$MANIFEST,TASK_RUNNER=$TASK_RUNNER,MODE=$MODE,OUTPUT_BASE=$OUTPUT_BASE,CHROM_FASTA_DIR=$CHROM_FASTA_DIR,RUN_PARALLELISM=$RUN_PARALLELISM,W=1200,INTERVAL_SIZE=1200,TUPLE_INDEX=3,MIN_REPORT_ARM=1000,TIMEOUT_SECONDS=0,BUILD_FIRST=0,REPEAT_TYPE=$REPEAT_TYPE,DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER=1,DW_IRF_DUPLICATE_CRITERIA_MODE=default,DW_IRF_SCRATCH_ROOT=$DW_IRF_SCRATCH_ROOT,DW_IRF_RUN_GROUP=$DW_IRF_RUN_GROUP,DW_IRF_RUN_ROOT=$DW_IRF_RUN_ROOT,DW_IRF_MAX_CONCURRENT_D=$DW_IRF_MAX_CONCURRENT_D,DW_IRF_MIN_FREE_SCRATCH_GB=$DW_IRF_MIN_FREE_SCRATCH_GB,DW_IRF_DRY_RUN=0,DW_IRF_COPY_COMPACT_TO_WORK=0,DW_IRF_KEEP_BULKY_DIAGNOSTICS=0,DW_IRF_VERBOSE_SHARED_CACHE_AUDIT=0,DW_IRF_KEEP_RAW_STDOUT=0,DW_IRF_KEEP_ALIGNIN_CANDIDATES=0,DW_IRF_KEEP_ALIGNOUT_CALLS=0,DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV=0,DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV=0,DW_IRF_LOG_TAIL_LINES=5000,DW_IRF_MAX_LOG_MB=25,DW_IRF_KEEP_TASK_INTERMEDIATES=0,D_STEP=$D_STEP,CHROMS=$CHROMS,PYTHON=python3"

if [[ "$DW_IRF_DRY_RUN" == "1" ]]; then
  echo "DRY_RUN: would submit $DRIVER"
  echo "task_count=$task_count"
  echo "manifest=$MANIFEST"
  exit 0
fi

job_out=$(sbatch --output="$OUTPUT_BASE/logs/slurm-multinode-%j.out" --export="$exports" "$DRIVER")
echo "$job_out"
job_id=$(awk '/Submitted batch job/ {id=$NF} END {print id}' <<< "$job_out")
cat > "$OUTPUT_BASE/submission.json" <<EOF
{
  "job_id": "$job_id",
  "submission_mode": "single_multinode_internal_queue",
  "assembly": "T2T-CHM13v2",
  "repeat_type": "$REPEAT_TYPE",
  "repeat_type_flag": "$REPEAT_TYPE_FLAG",
  "task_count": $task_count,
  "nodes": $NODES,
  "run_parallelism_per_node": $RUN_PARALLELISM,
  "max_simultaneous_node_workers": $NODES,
  "values_per_task": $VALUES_PER_TASK,
  "walltime": "$WALLTIME",
  "d_step": $D_STEP,
  "chromosomes": "$CHROMS",
  "mode": "$MODE",
  "output_base": "$OUTPUT_BASE",
  "copy_to_work": false,
  "raw_sequences_retained": false,
  "alignin_candidates_retained": false,
  "alignout_calls_retained": false,
  "task_intermediates_retained_after_collection": false,
  "based_on_actual_hg38_script": "submit_hg38_full_genome_p32_vista.sh"
}
EOF

echo "submission=$OUTPUT_BASE/submission.json"
echo "plan=$PREP_DIR/per_chrom_task_plan.tsv"
echo "manifest=$MANIFEST"
