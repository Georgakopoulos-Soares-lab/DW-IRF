#!/usr/bin/env bash
set -euo pipefail

# Compatibility wrapper around the canonical DW-IRF runner:
#   algorithms/DW-IRF/run_dw_irf.py
#
# Preferred new usage:
#   algorithms/DW-IRF/run_dw_irf.py --fasta X.fa --D 500000 --out-dir out
#
# Legacy usage kept for old notes/scripts:
#   DW_IRF_D=500000 DW_IRF_W=1200 DW_IRF_TUPLE_INDEX=3 \
#     algorithms/DW-IRF/run_dw_irf_local.sh X.fa out [IRF args...]

if [[ $# -lt 2 ]]; then
  echo "usage: DW_IRF_D=N [DW_IRF_W=N] [DW_IRF_INTERVAL_SIZE=N] [DW_IRF_TUPLE_INDEX=3] $0 input.fa out_dir [IRF args...]" >&2
  exit 2
fi

FASTA="$1"
OUT_DIR="$2"
shift 2

D="${DW_IRF_D:-1000}"
INTERVAL_SIZE="${DW_IRF_INTERVAL_SIZE:-1200}"
TUPLE_INDEX="${DW_IRF_TUPLE_INDEX:-3}"

ARGS=(--fasta "$FASTA" --D "$D" --interval-size "$INTERVAL_SIZE" --tuple-index "$TUPLE_INDEX" --out-dir "$OUT_DIR")
if [[ -n "${DW_IRF_W:-}" ]]; then
  ARGS+=(--W "$DW_IRF_W")
fi
if [[ $# -gt 0 ]]; then
  ARGS+=(-- "$@")
fi

"$(dirname "$0")/run_dw_irf.py" "${ARGS[@]}"
