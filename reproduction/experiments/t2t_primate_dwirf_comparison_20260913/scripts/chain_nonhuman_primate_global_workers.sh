#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -n "${REPO_ROOT:-}" ]]; then
  SUBMIT_WORKERS_SCRIPT="$REPO_ROOT/experiments/t2t_primate_dwirf_comparison_20260913/scripts/submit_nonhuman_primate_global_workers.sh"
else
  SUBMIT_WORKERS_SCRIPT="$SCRIPT_DIR/submit_nonhuman_primate_global_workers.sh"
fi
MANIFEST="${MANIFEST:?MANIFEST is required}"
OUTPUT_ROOT="${OUTPUT_ROOT:?OUTPUT_ROOT is required}"
CHAIN_WAVE_INDEX="${CHAIN_WAVE_INDEX:-1}"
CHAIN_MAX_WAVES="${CHAIN_MAX_WAVES:-12}"
CHAIN_MAX_FAILED_TASKS="${CHAIN_MAX_FAILED_TASKS:-50}"
PYTHON="${PYTHON:-python3}"

if (( CHAIN_WAVE_INDEX > CHAIN_MAX_WAVES )); then
  echo "chain wave $CHAIN_WAVE_INDEX exceeds CHAIN_MAX_WAVES=$CHAIN_MAX_WAVES; stopping"
  exit 0
fi

stats=$("$PYTHON" - "$MANIFEST" <<'PY'
import csv
import json
import sys
from pathlib import Path

manifest = Path(sys.argv[1])
total = 0
completed = 0
failed_or_partial = 0

with manifest.open(newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        total += 1
        task_id = row["task_id"]
        expected = int(row["n_d_values"])
        summary = (
            Path(row["output_base"])
            / "dup_cache_only"
            / row["chrom"]
            / "task_outputs"
            / f"task_{task_id}"
            / "task_summary.json"
        )
        if not summary.exists():
            continue
        try:
            data = json.loads(summary.read_text())
        except Exception:
            failed_or_partial += 1
            continue
        failed = int(data.get("failed_d_runs", 1) or 0)
        done = int(data.get("completed_d_runs", 0) or 0)
        if failed == 0 and done == expected:
            completed += 1
        else:
            failed_or_partial += 1

remaining = total - completed
print(f"total={total}")
print(f"completed={completed}")
print(f"remaining={remaining}")
print(f"failed_or_partial={failed_or_partial}")
PY
)
eval "$stats"

echo "chain_wave=$CHAIN_WAVE_INDEX total_tasks=$total completed_tasks=$completed remaining_tasks=$remaining failed_or_partial_summaries=$failed_or_partial"

if (( remaining == 0 )); then
  echo "all manifest tasks are complete; not submitting another wave"
  exit 0
fi

if (( failed_or_partial > CHAIN_MAX_FAILED_TASKS )); then
  echo "stopping chain: failed_or_partial_summaries=$failed_or_partial exceeds CHAIN_MAX_FAILED_TASKS=$CHAIN_MAX_FAILED_TASKS" >&2
  exit 4
fi

if (( CHAIN_WAVE_INDEX == CHAIN_MAX_WAVES )); then
  echo "stopping chain: reached CHAIN_MAX_WAVES=$CHAIN_MAX_WAVES with $remaining tasks still incomplete" >&2
  exit 5
fi

echo "submitting next worker wave for $remaining remaining tasks"
if [[ ! -x "$SUBMIT_WORKERS_SCRIPT" ]]; then
  echo "missing worker submission script: $SUBMIT_WORKERS_SCRIPT" >&2
  exit 6
fi
exec "$SUBMIT_WORKERS_SCRIPT"
