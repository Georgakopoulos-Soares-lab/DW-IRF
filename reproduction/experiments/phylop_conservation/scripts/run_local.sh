#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/../../.."
export PHYLOP_EXECUTION=local_bounded
: "${PHYLOP_WORK_DIR:?Set PHYLOP_WORK_DIR to a writable scratch directory}"
export PHYLOP_WORK_DIR
export PYTHONPATH="$PHYLOP_WORK_DIR/python_deps${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MPLCONFIGDIR="$PHYLOP_WORK_DIR/matplotlib"
PYTHON="${PHYLOP_PYTHON:-python3}"
SCRIPT=experiments/phylop_conservation/scripts
mkdir -p "$PHYLOP_WORK_DIR/python_deps"
if ! "$PYTHON" -c 'import pyBigWig; assert pyBigWig.remote and pyBigWig.numpy'; then
    "$PYTHON" -m pip install --no-deps --target "$PHYLOP_WORK_DIR/python_deps" pyBigWig==0.3.24
fi
"$PYTHON" "$SCRIPT/prepare_local_inputs.py"
"$PYTHON" "$SCRIPT/prepare_annotation.py"
"$PYTHON" "$SCRIPT/prepare_representatives.py"
"$PYTHON" "$SCRIPT/prepare_cohorts.py"
"$PYTHON" "$SCRIPT/validate.py"
"$PYTHON" "$SCRIPT/bounded_track.py"
"$PYTHON" "$SCRIPT/score_phylop.py"
"$PYTHON" "$SCRIPT/analyze.py"
"$PYTHON" experiments/phylop_conservation/plot.py
"$PYTHON" "$SCRIPT/validate.py"
"$PYTHON" "$SCRIPT/build_report.py"
