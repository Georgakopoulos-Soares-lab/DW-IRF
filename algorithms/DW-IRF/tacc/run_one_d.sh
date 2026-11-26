#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "usage: run_one_d.sh D" >&2
  exit 2
fi

D="$1"
LOCAL_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -z "${REPO_ROOT:-}" ]]; then
  if [[ -x "$LOCAL_SCRIPT_DIR/run_one_d.sh" && -d "$LOCAL_SCRIPT_DIR/../../.." ]]; then
    REPO_ROOT="$(cd "$LOCAL_SCRIPT_DIR/../../.." && pwd)"
  else
    echo "REPO_ROOT must be set when run_one_d.sh is launched from a copied Slurm script location" >&2
    exit 2
  fi
fi
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:-$LOCAL_SCRIPT_DIR}"
if [[ ! -f "$TACC_SCRIPT_DIR/tacc_safety.sh" ]]; then
  TACC_SCRIPT_DIR="$REPO_ROOT/algorithms/DW-IRF/tacc"
fi
SOFTWARE_ROOT="$(cd "$TACC_SCRIPT_DIR/../../.." && pwd)"
source "$TACC_SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy
FASTA="${FASTA:-$REPO_ROOT/data/t2t_hs1/chrY.hs1.fa}"
OUTPUT_ROOT="${OUTPUT_ROOT:-$DW_IRF_RUN_ROOT/chry_arm1k_d_sweep}"
W="${W:-1200}"
INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${TUPLE_INDEX:-3}"
TIMEOUT_SECONDS="${TIMEOUT_SECONDS:-0}"
PYTHON="${PYTHON:-python3}"
CHROM="${CHROM:-chrY}"
REPEAT_TYPE="${REPEAT_TYPE:-inverted}"
BUILD_FIRST="${BUILD_FIRST:-0}"
RUN_MARKER_ROOT="${RUN_MARKER_ROOT:-$OUTPUT_ROOT/run_markers}"
dwirf_assert_scratch_path "OUTPUT_ROOT" "$OUTPUT_ROOT"
dwirf_check_scratch_space "$OUTPUT_ROOT"
mkdir -p "$RUN_MARKER_ROOT"
MARKER_PREFIX="$RUN_MARKER_ROOT/D${D}_W${W}"
RUNNING_MARKER="$MARKER_PREFIX.running"
COMPLETE_MARKER="$MARKER_PREFIX.COMPLETE"
FAILED_MARKER="$MARKER_PREFIX.FAILED"
FAILED_SOFT_MARKER="$MARKER_PREFIX.FAILED_SOFT"

if [[ -f "$COMPLETE_MARKER" && -f "$OUTPUT_ROOT/runs/D${D}_W${W}/parsed_calls.tsv" ]]; then
  echo "DW-IRF skip: complete marker exists for D=$D W=$W"
  exit 0
fi

if mkdir "$RUNNING_MARKER" 2>/dev/null; then
  printf '%s\n' "pid=$$" "host=$(hostname 2>/dev/null || echo unknown)" "started=$(date +%Y-%m-%dT%H:%M:%S%z)" > "$RUNNING_MARKER/info.txt"
else
  if [[ -f "$RUNNING_MARKER/info.txt" ]]; then
    echo "DW-IRF warning: stale/running marker exists for D=$D W=$W: $RUNNING_MARKER" >&2
    mv "$RUNNING_MARKER" "$MARKER_PREFIX.running.stale.$(date +%s)" 2>/dev/null || true
    mkdir "$RUNNING_MARKER"
  else
    echo "DW-IRF error: cannot create running marker $RUNNING_MARKER" >&2
    exit 2
  fi
fi

if [[ -n "${TASK_OUTPUT_DIR:-}" ]]; then
  tmp_parent="${TMPDIR:-$DW_IRF_RUN_ROOT/tmp}"
  mkdir -p "$tmp_parent"
  dwirf_assert_scratch_path "temporary run parent" "$tmp_parent"
  RUN_DIR=$(mktemp -d "$tmp_parent/dw_irf_${CHROM}_D${D}_W${W}.XXXXXX")
  cleanup_run_dir=1
else
  RUN_DIR="$OUTPUT_ROOT/runs/D${D}_W${W}"
  mkdir -p "$RUN_DIR"
  cleanup_run_dir=0
fi

cleanup() {
  rm -rf "$RUNNING_MARKER" 2>/dev/null || true
  if [[ "$cleanup_run_dir" == "1" && -d "$RUN_DIR" ]]; then
    rm -rf "$RUN_DIR"
  fi
}
trap cleanup EXIT

export DW_IRF_CAP_INWARD_ALIGNMENT="${DW_IRF_CAP_INWARD_ALIGNMENT:-0}"
export DW_IRF_MIN_REPORT_ARM="${DW_IRF_MIN_REPORT_ARM:-1000}"
export DW_IRF_TUPLE_INDEX="$TUPLE_INDEX"
export DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER="${DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER:-1}"
export DW_IRF_ENFORCE_SCRATCH_PATHS=1
export DW_IRF_KEEP_BULKY_DIAGNOSTICS DW_IRF_KEEP_RAW_STDOUT DW_IRF_KEEP_ALIGNIN_CANDIDATES
export DW_IRF_KEEP_ALIGNOUT_CALLS DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV

mkdir -p "$RUN_DIR"
dwirf_assert_scratch_path "run directory" "$RUN_DIR"
dwirf_write_env_snapshot "$RUN_DIR/environment_snapshot.txt"

cd "$REPO_ROOT"
if [[ "$BUILD_FIRST" == "1" ]]; then
  make -C "$SOFTWARE_ROOT/algorithms/DW-IRF/full_source" dw_irf
fi

RUNNER=("$PYTHON" "$SOFTWARE_ROOT/algorithms/DW-IRF/run_dw_irf.py" --fasta "$FASTA" --D "$D" --W "$W" --interval-size "$INTERVAL_SIZE" --tuple-index "$TUPLE_INDEX" --out-dir "$RUN_DIR" --no-build)
if [[ "$TIMEOUT_SECONDS" != "0" && "$TIMEOUT_SECONDS" != "" ]]; then
  RUNNER+=(--timeout-seconds "$TIMEOUT_SECONDS")
fi
if [[ "${DW_IRF_SHARED_IR_CACHE_MODE:-none}" == "shared" || "${DW_IRF_USE_SHARED_MMAP:-0}" == "1" ]]; then
  export DW_IRF_SHARED_IR_CACHE_MODE=shared
  dwirf_configure_mmap "${CHROM}_D${D}_W${W}"
  RUNNER+=(--shared-ir-cache shared --shared-ir-cache-mmap-path "$DW_IRF_SHARED_IR_CACHE_MMAP_PATH" --shared-ir-cache-mmap-capacity "$DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY")
  if [[ -n "${DW_IRF_SHARED_IR_CACHE_MMAP_CENTER_BIN_SIZE:-}" ]]; then
    RUNNER+=(--shared-ir-cache-mmap-center-bin-size "$DW_IRF_SHARED_IR_CACHE_MMAP_CENTER_BIN_SIZE")
  fi
  if [[ "$DW_IRF_VERBOSE_SHARED_CACHE_AUDIT" != "1" ]]; then
    RUNNER+=(--no-shared-ir-cache-audit-logs)
  fi
fi

IRF_ARGS=(2 7 7 80 10 50 -d -h -ngs -r0)
case "$REPEAT_TYPE" in
  inverted)
    ;;
  mirror)
    IRF_ARGS+=(-mr)
    ;;
  everted)
    echo "Unsupported REPEAT_TYPE=$REPEAT_TYPE in DW-IRF inverted/mirror geometry runner" >&2
    exit 2
    ;;
  *)
    echo "Unknown REPEAT_TYPE=$REPEAT_TYPE" >&2
    exit 2
    ;;
esac
RUNNER+=(-- "${IRF_ARGS[@]}")

printf '%q ' "${RUNNER[@]}" > "$RUN_DIR/command.sh"
printf '\n' >> "$RUN_DIR/command.sh"

if [[ "$DW_IRF_DRY_RUN" == "1" ]]; then
  echo "DW-IRF dry run command: ${RUNNER[*]}"
  exit 0
fi

start_epoch=$(date +%s)
set +e
"${RUNNER[@]}"
exit_code=$?
set -e
end_epoch=$(date +%s)
runtime=$((end_epoch - start_epoch))

if [[ "$exit_code" != "0" && -s "$RUN_DIR/dw_irf.stderr.txt" ]]; then
  echo "DW-IRF failure stderr tail: D=$D exit_code=$exit_code" >&2
  tail -c 8192 "$RUN_DIR/dw_irf.stderr.txt" | sed "s/^/[D=$D] /" >&2
  echo >&2
fi

"$PYTHON" "$TACC_SCRIPT_DIR/compact_parse_run.py" \
  --run-dir "$RUN_DIR" \
  --D "$D" \
  --W "$W" \
  --interval-size "$INTERVAL_SIZE" \
  --chrom "$CHROM" \
  --delete-bulky || true

soft_fail=0
if [[ -f "$RUN_DIR/shared_ir_cache_stats.tsv" ]]; then
  overflow=$(awk -F '\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="shared_mmap_overflow_count") c=i; next} NR==2 && c{print $c+0}' "$RUN_DIR/shared_ir_cache_stats.tsv")
  overflow="${overflow:-0}"
  if [[ "$overflow" != "0" && "${DW_IRF_ALLOW_MMAP_OVERFLOW:-0}" != "1" ]]; then
    echo "DW-IRF warning: mmap overflow count=$overflow for D=$D" >&2
    soft_fail=1
  fi
fi

git_hash="NA"
if command -v git >/dev/null 2>&1; then
  git_hash=$(git rev-parse --short HEAD 2>/dev/null || echo NA)
fi
host=$(hostname 2>/dev/null || echo unknown)
metadata="$RUN_DIR/run_metadata.json"
# Re-run metadata writer with exported values visible to Python.
export RUNNER_COMMAND="${RUNNER[*]}"
export RUN_D="$D"
export RUN_W="$W"
export RUN_INTERVAL_SIZE="$INTERVAL_SIZE"
export RUN_TUPLE_INDEX="$TUPLE_INDEX"
export RUN_GIT_HASH="$git_hash"
export RUN_HOST="$host"
export RUN_RUNTIME="$runtime"
export RUN_EXIT_CODE="$exit_code"
export RUN_FASTA="$FASTA"
export RUN_REPO_ROOT="$SOFTWARE_ROOT"
"$PYTHON" - "$metadata" <<'PY'
import json, os, sys
path = sys.argv[1]
run_dir = os.path.dirname(path)
base_path = os.path.join(run_dir, "dw_irf_metadata.json")
base = {}
try:
    with open(base_path) as fh:
        base = json.load(fh)
except Exception:
    pass
base.update({
    "exact_command": os.environ.get("RUNNER_COMMAND", ""),
    "D": int(os.environ["RUN_D"]),
    "W": int(os.environ["RUN_W"]),
    "interval_size": int(os.environ["RUN_INTERVAL_SIZE"]),
    "tuple_index": int(os.environ["RUN_TUPLE_INDEX"]),
    "dw_irf_env": {k: os.environ.get(k, "") for k in sorted(os.environ) if k.startswith("DW_IRF_")},
    "git_commit_hash": os.environ.get("RUN_GIT_HASH", "NA"),
    "hostname": os.environ.get("RUN_HOST", "unknown"),
    "slurm_job_id": os.environ.get("SLURM_JOB_ID", "NA"),
    "slurm_array_task_id": os.environ.get("SLURM_ARRAY_TASK_ID", "NA"),
    "runtime_seconds": float(os.environ.get("RUN_RUNTIME", "0")),
    "exit_code": int(os.environ.get("RUN_EXIT_CODE", "1")),
    "input_fasta": os.environ.get("RUN_FASTA", ""),
    "binary_path": os.path.abspath(os.path.join(os.environ.get("RUN_REPO_ROOT", "."), "algorithms/DW-IRF/full_source/dw_irf")),
    "source_path": os.path.abspath(os.path.join(os.environ.get("RUN_REPO_ROOT", "."), "algorithms/DW-IRF/full_source/irf.3.c")),
})
with open(path, "w") as out:
    json.dump(base, out, indent=2)
    out.write("\n")
PY

cleanup_args=("$PYTHON" "$TACC_SCRIPT_DIR/cleanup_run_dir.py" --run-dir "$RUN_DIR")
if [[ "$exit_code" == "0" && "$soft_fail" == "0" ]]; then
  cleanup_args+=(--success)
fi
if [[ -n "${DW_IRF_SHARED_IR_CACHE_MMAP_PATH:-}" ]]; then
  cleanup_args+=(--mmap-path "$DW_IRF_SHARED_IR_CACHE_MMAP_PATH")
fi
"${cleanup_args[@]}" || true

required_ok=1
for required in "$RUN_DIR/parsed_calls.tsv" "$RUN_DIR/run_metadata.json" "$RUN_DIR/dw_irf_metadata.json"; do
  [[ -f "$required" ]] || required_ok=0
done
if [[ "${DW_IRF_SHARED_IR_CACHE_MODE:-none}" == "shared" && ! -f "$RUN_DIR/shared_ir_cache_stats.tsv" ]]; then
  required_ok=0
fi
if [[ "$exit_code" == "0" && "$required_ok" == "1" && "$soft_fail" == "0" ]]; then
  touch "$COMPLETE_MARKER"
elif [[ "$exit_code" == "0" && "$soft_fail" != "0" ]]; then
  touch "$FAILED_SOFT_MARKER"
else
  touch "$FAILED_MARKER"
fi

if [[ -n "${TASK_OUTPUT_DIR:-}" ]]; then
  parsed_calls="$RUN_DIR/parsed_calls.tsv"
  parsed_count=0
  if [[ -f "$parsed_calls" ]]; then
    parsed_count=$(( $(wc -l < "$parsed_calls") - 1 ))
    if [[ "$parsed_count" -lt 0 ]]; then parsed_count=0; fi
  fi
  "$PYTHON" "$TACC_SCRIPT_DIR/append_task_output.py" \
    --lock "$TASK_APPEND_LOCK" \
    --parsed-calls "$parsed_calls" \
    --task-calls "$TASK_CALLS_TSV" \
    --task-status "$TASK_STATUS_TSV" \
    --D "$D" \
    --runtime "$runtime" \
    --exit-code "$exit_code" \
    --parsed-count "$parsed_count" \
    --hostname "$host" \
    --task-id "${SLURM_ARRAY_TASK_ID:-local}"
  # Failures are recorded, but returning success lets xargs finish every D.
  exit 0
fi

if [[ "$soft_fail" != "0" ]]; then
  exit 1
fi
exit "$exit_code"
