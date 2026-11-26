#!/usr/bin/env python3
"""Recollect existing integer circular-shift traces; never run pairing nulls."""
import argparse, importlib.util, json
from collections import defaultdict
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
spec=importlib.util.spec_from_file_location('reference',Path(__file__).with_name('reference_cna_collector.py'))
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.NULL_MODELS=['circular_shift_null']
oldread=m.read_tsv
def filtered(path):
 for r in oldread(path):
  if r.get('model') in ['observed','circular_shift_null']:yield r
m.read_tsv=filtered
a.out.mkdir(parents=True,exist_ok=True)
allcounts=defaultdict(lambda:[0,0]);allstats=defaultdict(lambda:[0,0,0,0]);allhist=defaultdict(lambda:defaultdict(int))
chromcounts=[];chromhom=[];chromboundary=[]
for chrom in m.CHROMS:
 counts=m.collect_counts(a.source,[chrom]);stats,hist=m.collect_homology(a.source,[chrom])
 for key,v in counts.items():
  for i,x in enumerate(v):allcounts[key][i]+=x
 for key,v in stats.items():
  for i,x in enumerate(v):allstats[key][i]+=x
 for key,v in hist.items():
  for b,x in v.items():allhist[key][b]+=x
 chromcounts.extend(m.add_chrom(m.make_metric_rows(counts,['any_arm_breakpoint','exactly_one_breakpoint_in_arm','both_breakpoints_in_arms','same_ir_paired_arm_breakpoint','single_arm_breakpoint_outside_same_ir'],m.NULL_MODELS),chrom))
 chromhom.extend(m.add_chrom(m.make_homology_rows(stats,hist),chrom))
 chromboundary.extend(m.add_chrom(m.collect_boundary(a.source,[chrom]),chrom))
 print('Collected circular traces',chrom,flush=True)
m.write_tsv(a.out/'cna_null_counts_genomewide.tsv',m.make_metric_rows(allcounts,['any_arm_breakpoint','exactly_one_breakpoint_in_arm','both_breakpoints_in_arms','same_ir_paired_arm_breakpoint','single_arm_breakpoint_outside_same_ir'],m.NULL_MODELS))
m.write_tsv(a.out/'cna_null_counts_by_chrom.tsv',chromcounts)
m.write_tsv(a.out/'cna_null_homology_genomewide.tsv',m.make_homology_rows(allstats,allhist))
m.write_tsv(a.out/'cna_null_homology_by_chrom.tsv',chromhom)
m.write_tsv(a.out/'cna_null_homology_distribution.tsv',m.make_homology_distribution_rows(allhist))
m.write_tsv(a.out/'cna_null_boundary_genomewide.tsv',m.collect_boundary(a.source,m.CHROMS))
m.write_tsv(a.out/'cna_null_boundary_by_chrom.tsv',chromboundary)
audit=dict(source=str(a.source),null_model='circular_shift_null',new_simulations=0,
           method='Recomputed exact count-based ratios and linear 2.5/97.5 percentiles from stored 1000 circular iterations; same binned-median definition as original.',
           pairing_null_used=False,chromosomes=24)
(a.out/'cna_null_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
