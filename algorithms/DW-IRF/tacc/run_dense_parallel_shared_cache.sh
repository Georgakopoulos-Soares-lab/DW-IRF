#!/usr/bin/env bash
set -euo pipefail

LOCAL_SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$LOCAL_SCRIPT_DIR/../../.." && pwd)}"
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:-$REPO_ROOT/algorithms/DW-IRF/tacc}"
source "$TACC_SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy

CHROM="${CHROM:?CHROM is required, e.g. chr1 or chrY}"
FASTA="${FASTA:?FASTA is required}"
FASTA="$(dwirf_realpath "$FASTA")"
if [[ ! -f "$FASTA" || ! -r "$FASTA" ]]; then
  echo "DW-IRF error: FASTA is not a readable file: $FASTA" >&2
  exit 2
fi
D_START="${D_START:-400000}"
D_END="${D_END:-450000}"
D_STEP="${D_STEP:-2000}"
D_VALUES_FILE="${D_VALUES_FILE:-}"
FULL_SWEEP="${FULL_SWEEP:-0}"
D_VALUE_CHROM="${D_VALUE_CHROM:-}"
W="${W:-1200}"
INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${TUPLE_INDEX:-3}"
MIN_REPORT_ARM="${MIN_REPORT_ARM:-1000}"
PYTHON="${PYTHON:-python3}"
RUN_PARALLELISM="${RUN_PARALLELISM:-$DW_IRF_MAX_CONCURRENT_D}"
if [[ ! "$RUN_PARALLELISM" =~ ^[1-9][0-9]*$ ]]; then
  echo "DW-IRF error: RUN_PARALLELISM must be a positive integer" >&2
  exit 2
fi
if (( RUN_PARALLELISM > DW_IRF_MAX_CONCURRENT_D )); then
  echo "DW-IRF note: capping RUN_PARALLELISM=$RUN_PARALLELISM to DW_IRF_MAX_CONCURRENT_D=$DW_IRF_MAX_CONCURRENT_D"
  RUN_PARALLELISM="$DW_IRF_MAX_CONCURRENT_D"
fi

if [[ "$FULL_SWEEP" == "1" ]]; then
  RANGE_LABEL="full_step${D_STEP}"
  D_START_LABEL="full"
  D_END_LABEL="full"
elif [[ -n "$D_VALUES_FILE" ]]; then
  RANGE_LABEL="custom_step${D_STEP}"
  D_START_LABEL="custom"
  D_END_LABEL="custom"
else
  RANGE_LABEL="D${D_START}_${D_END}_step${D_STEP}"
  D_START_LABEL="$D_START"
  D_END_LABEL="$D_END"
fi

OUTPUT_ROOT="${OUTPUT_ROOT:-$DW_IRF_RUN_ROOT/dense_parallel_shared_cache/${CHROM}_${RANGE_LABEL}}"
OUTPUT_ROOT="$(dwirf_realpath "$OUTPUT_ROOT")"
dwirf_assert_scratch_path "OUTPUT_ROOT" "$OUTPUT_ROOT"
dwirf_check_scratch_space "$OUTPUT_ROOT"
mkdir -p "$OUTPUT_ROOT/logs" "$OUTPUT_ROOT/mmap_cache"
dwirf_write_env_snapshot "$OUTPUT_ROOT/environment_snapshot.txt"

if [[ "$FULL_SWEEP" == "1" ]]; then
  D_VALUES="$OUTPUT_ROOT/d_values_full_step${D_STEP}.txt"
  d_value_args=(
    --fasta "$FASTA"
    --out "$D_VALUES"
    --out-dir "$OUTPUT_ROOT"
    --d-step "$D_STEP"
    --w "$W"
    --interval-size "$INTERVAL_SIZE"
  )
  if [[ -n "$D_VALUE_CHROM" ]]; then
    d_value_args+=(--chrom "$D_VALUE_CHROM")
  fi
  "$PYTHON" "$TACC_SCRIPT_DIR/generate_d_values.py" "${d_value_args[@]}" \
    > "$OUTPUT_ROOT/logs/generate_d_values.log" 2>&1
elif [[ -n "$D_VALUES_FILE" ]]; then
  D_VALUES="$OUTPUT_ROOT/d_values_custom.txt"
  cp "$D_VALUES_FILE" "$D_VALUES"
else
  D_VALUES="$OUTPUT_ROOT/d_values_${D_START}_${D_END}_step${D_STEP}.txt"
  "$PYTHON" - "$D_START" "$D_END" "$D_STEP" "$D_VALUES" <<'PY'
import sys
try:
    start, end, step = map(int, sys.argv[1:4])
    if not 0 <= start <= end or step <= 0:
        raise ValueError
except ValueError:
    raise SystemExit("DW-IRF error: require integer distances 0 <= D_START <= D_END and D_STEP > 0")
with open(sys.argv[4], "w") as out:
    for d in range(start, end + 1, step):
        out.write(f"{d}\n")
PY
fi
"$PYTHON" - "$D_VALUES" <<'PY'
from pathlib import Path
import sys

path = Path(sys.argv[1])
try:
    distances = [int(line) for line in path.read_text().splitlines() if line.strip()]
    if not distances or min(distances) < 0 or len(distances) != len(set(distances)):
        raise ValueError
except ValueError:
    raise SystemExit("DW-IRF error: expected a nonempty list of unique non-negative integer distances")
path.write_text("".join(f"{d}\n" for d in distances))
PY
D_VALUE_COUNT="$(wc -l < "$D_VALUES" | tr -d '[:space:]')"

cd "$REPO_ROOT"
make -C algorithms/DW-IRF/full_source dw_irf

export REPO_ROOT TACC_SCRIPT_DIR FASTA OUTPUT_ROOT W INTERVAL_SIZE TUPLE_INDEX PYTHON CHROM
export BUILD_FIRST=0
export DW_IRF_MIN_REPORT_ARM="$MIN_REPORT_ARM"
export DW_IRF_POST_ALIGNOUT_CONTAINMENT="${DW_IRF_POST_ALIGNOUT_CONTAINMENT:-1}"
export DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS="${DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS:-1}"
export DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS="${DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS:-1200}"
export DW_IRF_DUP_REJECTION_CACHE_RADIUS="$DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS"
export DW_IRF_CAP_INWARD_ALIGNMENT="${DW_IRF_CAP_INWARD_ALIGNMENT:-0}"
export DW_IRF_CAP_OUTWARD_ALIGNMENT="${DW_IRF_CAP_OUTWARD_ALIGNMENT:-0}"
export DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER="${DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER:-1}"
export DW_IRF_SHARED_IR_CACHE_MODE=shared
export DW_IRF_USE_SHARED_MMAP=1
export DW_IRF_SHARED_IR_CACHE_MMAP_PATH="${DW_IRF_SHARED_IR_CACHE_MMAP_PATH:-$OUTPUT_ROOT/mmap_cache/shared_${CHROM}_${RANGE_LABEL}.mmap}"
export DW_IRF_KEEP_MMAP=1
export DW_IRF_VERBOSE_SHARED_CACHE_AUDIT="${DW_IRF_VERBOSE_SHARED_CACHE_AUDIT:-0}"
dwirf_configure_mmap "${CHROM}_${RANGE_LABEL}"

start_epoch=$(date +%s)
echo "DW-IRF dense parallel shared-cache run"
echo "chrom=$CHROM d_start=$D_START_LABEL d_end=$D_END_LABEL d_step=$D_STEP W=$W interval_size=$INTERVAL_SIZE"
echo "d_values=$D_VALUES d_value_count=$D_VALUE_COUNT"
echo "parallelism=$RUN_PARALLELISM output_root=$OUTPUT_ROOT"
echo "shared_mmap=$DW_IRF_SHARED_IR_CACHE_MMAP_PATH capacity=$DW_IRF_SHARED_IR_CACHE_MMAP_CAPACITY"
if [[ "$DW_IRF_DRY_RUN" == "1" ]]; then
  echo "DW-IRF dry run: would execute D values from $D_VALUES with shared mmap and parallelism $RUN_PARALLELISM"
  exit 0
fi

xargs -n 1 -P "$RUN_PARALLELISM" "$TACC_SCRIPT_DIR/run_one_d.sh" < "$D_VALUES"

filter_start=$(date +%s)
"$PYTHON" "$TACC_SCRIPT_DIR/compact_stream_filter_existing.py" \
  --runs-root "$OUTPUT_ROOT/runs" \
  --out-dir "$OUTPUT_ROOT/post_alignout_filter" \
  --d-values "$D_VALUES" \
  --min-arm-len "$MIN_REPORT_ARM" \
  --containment-tolerance-bp 0 \
  > "$OUTPUT_ROOT/logs/post_alignout_filter.log" 2>&1
filter_end=$(date +%s)

"$PYTHON" "$TACC_SCRIPT_DIR/summarize_dense_parallel_timing.py" \
  --output-root "$OUTPUT_ROOT" \
  --d-values "$D_VALUES" \
  --W "$W" \
  --chrom "$CHROM" \
  --post-filter-summary "$OUTPUT_ROOT/post_alignout_filter/compact_filter_summary.json" \
  > "$OUTPUT_ROOT/dense_parallel_runtime_summary.txt"

end_epoch=$(date +%s)
cat > "$OUTPUT_ROOT/dense_parallel_walltime.tsv" <<EOF
chrom	d_start	d_end	d_step	parallelism	scanner_wall_seconds	post_alignout_filter_wall_seconds	total_wall_seconds	output_root
$CHROM	$D_START_LABEL	$D_END_LABEL	$D_STEP	$RUN_PARALLELISM	$((filter_start - start_epoch))	$((filter_end - filter_start))	$((end_epoch - start_epoch))	$OUTPUT_ROOT
EOF

if [[ "${DW_IRF_KEEP_MMAP_AFTER_DENSE_RUN:-0}" != "1" ]]; then
  rm -f "$DW_IRF_SHARED_IR_CACHE_MMAP_PATH"
fi
echo "summary=$OUTPUT_ROOT/dense_parallel_runtime_summary.txt"
echo "timing=$OUTPUT_ROOT/dense_parallel_time_bucket_summary.tsv"
