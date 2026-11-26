#!/bin/bash
set -euo pipefail
task_exp_dir="$(cd "$(dirname "$0")/.." && pwd)"
task_repo_dir="$(cd "$task_exp_dir/../.." && pwd)"
cd "$task_repo_dir"
export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$task_exp_dir/cache/matplotlib"
export XDG_CACHE_HOME="$task_exp_dir/cache"
export TMPDIR="$task_exp_dir/cache/tmp"
mkdir -p "$TMPDIR" "$task_exp_dir/logs"
task_python="${PYTHON:-python3}"
if [ ! -f "$task_exp_dir/metadata/protected_baseline.json.gz" ]; then
  "$task_python" "$task_exp_dir/scripts/provenance.py" snapshot > "$task_exp_dir/logs/provenance_snapshot.log" 2>&1
fi
for task_step in inspect_inputs cluster_alleles statistics_analysis plot_results validate build_report; do
  "$task_python" "$task_exp_dir/scripts/$task_step.py" > "$task_exp_dir/logs/$task_step.log" 2>&1
done
"$task_python" "$task_exp_dir/scripts/provenance.py" verify > "$task_exp_dir/logs/provenance_validation.log" 2>&1
