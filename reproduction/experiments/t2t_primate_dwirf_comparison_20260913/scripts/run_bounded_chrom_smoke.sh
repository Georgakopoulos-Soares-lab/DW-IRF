#!/usr/bin/env bash
set -euo pipefail

# Fast end-to-end DW-IRF smoke: run a bounded D subset on one prepared
# chromosome, then execute the same compact/containment filter used by the
# full chromosome workflow.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EXP_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
REPO_ROOT="${REPO_ROOT:-$(cd "$EXP_DIR/../.." && pwd)}"
TACC_SCRIPT_DIR="${TACC_SCRIPT_DIR:-${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/tacc}"
source "$TACC_SCRIPT_DIR/tacc_safety.sh"
dwirf_init_scratch_policy

MODE="${MODE:-dup_cache_only}"
SPECIES="${SPECIES:-bonobo}"
CHROM="${CHROM:-chrY_pat_hsaY}"
DATA_ROOT="${DATA_ROOT:-$REPO_ROOT/data/t2t_primates_primary}"
CHROM_FASTA_DIR="${CHROM_FASTA_DIR:-$DATA_ROOT/$SPECIES/chromosomes}"
CHROM_FASTA_SUFFIX="${CHROM_FASTA_SUFFIX:-.fa}"
OUTPUT_BASE="${OUTPUT_BASE:-$DW_IRF_RUN_ROOT/t2t_primate_bounded_smoke}"
CHROM_DIR="$OUTPUT_BASE/$MODE/$CHROM"
CHROM_FASTA="$CHROM_FASTA_DIR/${CHROM}${CHROM_FASTA_SUFFIX}"

D_STEP="${D_STEP:-2000}"
W="${W:-1200}"
INTERVAL_SIZE="${INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${TUPLE_INDEX:-3}"
MIN_REPORT_ARM="${MIN_REPORT_ARM:-1000}"
RUN_PARALLELISM="${RUN_PARALLELISM:-24}"
PYTHON="${PYTHON:-python3}"

if [[ "$MODE" != "dup_cache_only" ]]; then
  echo "Only MODE=dup_cache_only is supported for this smoke." >&2
  exit 2
fi
if [[ ! -s "$CHROM_FASTA" ]]; then
  echo "Missing chromosome FASTA: $CHROM_FASTA" >&2
  exit 2
fi

dwirf_assert_scratch_path "OUTPUT_BASE" "$OUTPUT_BASE"
dwirf_check_scratch_space "$OUTPUT_BASE"
mkdir -p "$CHROM_DIR/logs" "$CHROM_DIR/runs" "$CHROM_DIR/tables"

make -C "${DWIRF_SOFTWARE_ROOT:-$REPO_ROOT/..}/algorithms/DW-IRF/full_source" dw_irf

D_VALUES="$CHROM_DIR/d_values_bounded_smoke.txt"
cat > "$D_VALUES" <<'EOF'
0
2000
4000
6000
8000
10000
20000
40000
80000
160000
320000
512000
1024000
2048000
4096000
8192000
12288000
16384000
24576000
32768000
40960000
46642000
EOF

chrom_start_epoch=$(date +%s)
chrom_start_iso=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
cat > "$CHROM_DIR/chromosome_run_metadata.json" <<EOF
{
  "mode": "$MODE",
  "species": "$SPECIES",
  "chrom": "$CHROM",
  "bounded_smoke": true,
  "start_time_utc": "$chrom_start_iso",
  "repo_root": "$REPO_ROOT",
  "chromosome_fasta": "$CHROM_FASTA",
  "output_dir": "$CHROM_DIR",
  "d_values": "$D_VALUES",
  "d_step": $D_STEP,
  "w": $W,
  "interval_size": $INTERVAL_SIZE,
  "tuple_index": $TUPLE_INDEX,
  "min_report_arm": $MIN_REPORT_ARM,
  "run_parallelism": $RUN_PARALLELISM,
  "slurm_job_id": "${SLURM_JOB_ID:-NA}"
}
EOF

case "$MODE" in
  dup_cache_only)
    export DW_IRF_CAP_INWARD_ALIGNMENT=0
    export DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS=1
    export DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS="${DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS:-${DW_IRF_DUP_REJECTION_CACHE_RADIUS:-1200}}"
    export DW_IRF_DUP_REJECTION_CACHE_RADIUS="$DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS"
    export REPEAT_TYPE="${REPEAT_TYPE:-inverted}"
    ;;
esac

export REPO_ROOT TACC_SCRIPT_DIR
export FASTA="$CHROM_FASTA"
export OUTPUT_ROOT="$CHROM_DIR"
export CHROM W INTERVAL_SIZE TUPLE_INDEX PYTHON
export BUILD_FIRST=0
export TIMEOUT_SECONDS="${TIMEOUT_SECONDS:-0}"
export DW_IRF_MIN_REPORT_ARM="$MIN_REPORT_ARM"
export DW_IRF_POST_ALIGNOUT_CONTAINMENT="${DW_IRF_POST_ALIGNOUT_CONTAINMENT:-1}"
export DW_IRF_TUPLE_INDEX="$TUPLE_INDEX"
export DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER="${DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER:-1}"

echo "bounded smoke chrom=$CHROM d_values=$(wc -l < "$D_VALUES") run_parallelism=$RUN_PARALLELISM"
xargs -n 1 -P "$RUN_PARALLELISM" "$TACC_SCRIPT_DIR/run_one_d.sh" < "$D_VALUES"

"$PYTHON" "$TACC_SCRIPT_DIR/compact_stream_filter_existing.py" \
  --runs-root "$CHROM_DIR/runs" \
  --out-dir "$CHROM_DIR" \
  --d-values "$D_VALUES" \
  --min-arm-len "$MIN_REPORT_ARM" \
  --containment-tolerance-bp 0 | tee "$CHROM_DIR/logs/collect.log"

chrom_end_epoch=$(date +%s)
chrom_end_iso=$(date -u +"%Y-%m-%dT%H:%M:%SZ")
"$PYTHON" - "$CHROM_DIR/chromosome_run_metadata.json" "$chrom_end_iso" "$chrom_start_epoch" "$chrom_end_epoch" <<'PY'
import json, sys
path, end_iso, start_epoch, end_epoch = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
data = json.load(open(path))
data["end_time_utc"] = end_iso
data["runtime_seconds"] = end_epoch - start_epoch
data["exit_status"] = 0
with open(path, "w") as out:
    json.dump(data, out, indent=2)
    out.write("\n")
PY
