#!/bin/bash
#SBATCH -J hprc_pav_inv_extract
#SBATCH -p gh-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 12
#SBATCH -t 02:00:00

set -euo pipefail

ROOT=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912
EXP="$ROOT/experiment"
WORK=${DWIRF_WORK_ROOT:-$PWD/results}/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912

mkdir -p "$EXP/logs" "$ROOT/stage" "$ROOT/compact/per_sample" "$ROOT/compact/success" "$WORK"

{
    echo "job_id=${SLURM_JOB_ID:-manual}"
    echo "host=$(hostname)"
    echo "started=$(date -Is)"
    echo "concurrency=6"
    echo "staging_policy=delete full PAV VCF and TBI after verified inversion extraction"
    python3 --version
} > "$EXP/metadata/extraction_job_environment.txt"

python3 "$EXP/scripts/extract_pav_inversions.py" \
    --manifest "$EXP/metadata/inputs.tsv" \
    --stage-dir "$ROOT/stage" \
    --output-dir "$ROOT/compact/per_sample" \
    --success-dir "$ROOT/compact/success" \
    --summary "$EXP/metadata/extraction_manifest.tsv" \
    --concurrency 6

test "$(find "$ROOT/stage" -type f | wc -l)" -eq 0
test "$(find "$ROOT/compact/per_sample" -type f -name '*.pav_inversions.tsv.gz' | wc -l)" -eq 231
test "$(find "$ROOT/compact/success" -type f -name '*.json' | wc -l)" -eq 231

{
    echo "finished=$(date -Is)"
    du -sh "$ROOT/compact"
    echo "remaining_staged_files=$(find "$ROOT/stage" -type f | wc -l)"
} >> "$EXP/metadata/extraction_job_environment.txt"

rsync -a "$EXP/scripts/" "$WORK/scripts/"
rsync -a "$EXP/metadata/" "$WORK/metadata/"
rsync -a "$ROOT/compact/" "$WORK/compact/"
