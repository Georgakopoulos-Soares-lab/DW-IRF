#!/usr/bin/env bash
#SBATCH -J primate_ir_summary
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 08:00:00
#SBATCH --array=0-5%3

set -euo pipefail

ROOT="${REPO_ROOT:-${SLURM_SUBMIT_DIR:-$PWD}}"
EXPERIMENT="${EXP_DIR:-$ROOT/experiments/t2t_primate_dwirf_comparison_20260913}"
MANIFEST="${MANIFEST:-$EXPERIMENT/comparative_summary/catalogue_manifest.tsv}"
OUTDIR="${OUT_DIR:-$EXPERIMENT/comparative_summary/species}"
SCRIPT="$ROOT/algorithms/DW-IRF/analysis_scripts/summarize_primate_catalogue.py"
METADATA="${NUCLEAR_TSV:-$EXPERIMENT/metadata/nonhuman_primate_primary_chromosomes.nuclear.tsv}"

mkdir -p "$OUTDIR"
line=$(awk -F '\t' -v row="$((SLURM_ARRAY_TASK_ID + 2))" 'NR == row { print; exit }' "$MANIFEST")
IFS=$'\t' read -r species expected_count catalogue expected_sha256 <<< "$line"

if [[ -z "${species:-}" || -z "${catalogue:-}" ]]; then
    echo "Could not resolve manifest row for task $SLURM_ARRAY_TASK_ID" >&2
    exit 2
fi

python3 "$SCRIPT" \
    --species "$species" \
    --metadata "$METADATA" \
    --catalogue "$catalogue" \
    --outdir "$OUTDIR" \
    --expected-count "$expected_count" \
    --expected-sha256 "$expected_sha256" \
    --sort-threads "$SLURM_CPUS_PER_TASK"
