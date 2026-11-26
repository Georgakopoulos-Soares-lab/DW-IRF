#!/bin/bash
#SBATCH -J paper-ci-counts
#SBATCH -p gg
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH -t 00:30:00
set -euo pipefail
exp=${DWIRF_WORK_ROOT:-$PWD/results}/paper_intervals_20261017
scratch=${DWIRF_SCRATCH_PARENT:-$PWD/results/scratch}/paper_intervals_20261017
mkdir -p "$scratch" "$exp/results" "$exp/metadata"
g++ -std=c++17 -O3 "$exp/scripts/count_tcga_mutations.cpp" -o "$scratch/count_snv"
g++ -std=c++17 -O3 "$exp/scripts/count_cna_patients.cpp" -o "$scratch/count_cna"
irroot=${DWIRF_WORK_ROOT:-$PWD/results}/full_genome_sweep_hg38_p32_20260730
oldcna=${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_cna_breakpoint_ir_enrichment_hg38_20260828
bed=${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/experiments/tcga_ir_repeat_enrichment_hg38_native_20261005/annotations/hg38_ir_arms.native_merged.bed
raw=${DWIRF_SCRATCH_ROOT:-$PWD/results/scratch}/input/tcga_combined_variants_hg38
if [[ ! -s "$exp/results/cna_null_audit.json" ]];then
 python3 "$exp/scripts/recompute_cna_null.py" --source "$oldcna" --out "$exp/results" > "$exp/metadata/cna_null_recollection.log" 2>&1 &
 nullpid=$!
else nullpid='';fi
if [[ ! -s "$exp/results/cna_boundary_trace_completeness.json" ]];then
 python3 "$exp/scripts/recompute_complete_boundary.py" --source "$oldcna" --out "$exp/results" > "$exp/metadata/cna_boundary_trace_audit.log" 2>&1 &
 boundarypid=$!
else boundarypid='';fi
python3 - "$irroot" "$scratch" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1])/'chromosomes'
sizes=[]
for f in p.glob('*.fai'):
 for line in f.read_text().splitlines():
  v=line.split('\t');sizes.append((v[0],int(v[1])))
assert len(sizes)==24,(p,len(sizes))
Path(sys.argv[2]+'/hg38.sizes').write_text(''.join(f'{c}\t{n}\n' for c,n in sizes))
PY
pids=()
for i in {0..7}; do
 "$scratch/count_snv" "$raw" "$bed" "$scratch/hg38.sizes" "$i" 8 "$exp/results/snv_patients_$i.tsv" 0 > "$exp/metadata/snv_$i.log" 2>&1 &
 pids+=("$!")
done
for batch in {0..3}; do
 cpids=()
 chroms=(chr{1..22} chrX chrY)
 for i in {0..5}; do
  idx=$((batch*6+i));chrom=${chroms[$idx]}
  if [[ -s "$exp/results/$chrom.cna_patients.tsv.gz" ]] && gzip -t "$exp/results/$chrom.cna_patients.tsv.gz";then
   continue
  fi
  ("$scratch/count_cna" "$chrom" "$oldcna/cnv_by_chrom" "$irroot" "$irroot/chromosomes" "$scratch/$chrom.cna_patients.tsv" > "$exp/metadata/$chrom.log" 2>&1
   gzip -c "$scratch/$chrom.cna_patients.tsv" > "$exp/results/$chrom.cna_patients.tsv.gz") &
  cpids+=("$!")
 done
 for pid in "${cpids[@]}";do wait "$pid";done
done
failed=0
for pid in "${pids[@]}";do wait "$pid" || failed=1;done
if [[ -n "$nullpid" ]];then wait "$nullpid" || failed=1;fi
if [[ -n "$boundarypid" ]];then wait "$boundarypid" || failed=1;fi
test "$failed" -eq 0
echo 'All patient counts completed; no null simulations rerun.'
