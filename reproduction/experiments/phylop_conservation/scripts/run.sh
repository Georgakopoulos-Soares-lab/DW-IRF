#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
export PYTHONDONTWRITEBYTECODE=1
: "${SLURM_JOB_ID:?Submit this analysis through Slurm on TACC Vista}"
: "${PHYLOP_WORK_DIR:?Use an external TACC scratch/work directory}"
if [[ "${TACC_SYSTEM:-}" != vista ]]; then
    echo 'This genomic analysis must run on TACC Vista.' >&2
    exit 1
fi
PYTHON="${PHYLOP_PYTHON:-$PHYLOP_WORK_DIR/python_env/bin/python}"
SCRIPT=experiments/phylop_conservation/scripts
"$PYTHON" "$SCRIPT/fetch_inputs.py"
"$PYTHON" "$SCRIPT/prepare_annotation.py"
"$PYTHON" "$SCRIPT/prepare_representatives.py"
"$PYTHON" "$SCRIPT/prepare_cohorts.py"
"$PYTHON" "$SCRIPT/validate.py"
"$PYTHON" "$SCRIPT/score_phylop.py"
"$PYTHON" "$SCRIPT/analyze.py"
"$PYTHON" experiments/phylop_conservation/plot.py
"$PYTHON" "$SCRIPT/validate.py"
"$PYTHON" "$SCRIPT/build_report.py"
