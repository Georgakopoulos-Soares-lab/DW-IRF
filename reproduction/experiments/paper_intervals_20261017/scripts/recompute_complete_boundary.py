#!/usr/bin/env python3
"""Exclude incomplete stored circular iterations from CNA boundary summaries."""
import argparse,csv,importlib.util,json
from collections import defaultdict
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
spec=importlib.util.spec_from_file_location('reference',Path(__file__).with_name('reference_cna_collector.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
global_counts=defaultdict(lambda:[0,0]);excluded=[];bad=[]
def summarize(counts,scope):
 rows=[]
 groups=defaultdict(list)
 for k2 in counts:
  if k2[0]=='circular_shift_null':groups[k2[2:]].append(k2[1])
 for k in sorted(k for k in counts if k[0]=='observed'):
  _,_,typ,length,boundary,distance=k;obs_n,obs_total=counts[k]
  obs=obs_n/obs_total if obs_total else float('nan')
  iterations=sorted(groups[k[2:]])
  vals=[];ns=[]
  for it in iterations:
   n,total=counts['circular_shift_null',it,typ,length,boundary,distance]
   if total!=obs_total:
    excluded.append(dict(scope=scope,cna_type=typ,length_stratum=length,boundary_type=boundary,distance_bin=distance,iteration=it,expected_total=obs_total,available_total=total));continue
   ns.append(n);vals.append(n/total if total else float('nan'))
  if len(vals)<1000 and not any(x['scope']==scope and x['cna_type']==typ and x['length_stratum']==length and x['boundary_type']==boundary and x['distance_bin']==distance for x in excluded):
   excluded.append(dict(scope=scope,cna_type=typ,length_stratum=length,boundary_type=boundary,distance_bin=distance,iteration='missing',expected_total=obs_total,available_total='missing'))
  r=dict(null_model='circular_shift_null',cna_type=typ,length_stratum=length,boundary_type=boundary,distance_bin=distance,observed_breakpoint_count=obs_n,observed_total_breakpoints=obs_total,observed_fraction=obs,mean_null_count=sum(ns)/len(ns) if ns else float('nan'),**m.summarize_null(obs,vals),null_iterations=len(vals))
  rows.append(m.add_fraction_percent_columns(r))
 return rows
bychrom=[]
for chrom in m.CHROMS:
 counts=defaultdict(lambda:[0,0]);path=a.source/'results/by_chrom'/f'{chrom}.boundary_distance_counts.tsv'
 with path.open() as f:
  for line,r in enumerate(csv.DictReader(f,delimiter='\t'),2):
   if r.get('model') not in ['observed','circular_shift_null']:continue
   try:key=(r['model'],int(r['iteration']),r['cna_type'],r['length_stratum'],r['boundary_type'],r['distance_bin']);n=int(r['breakpoint_count']);total=int(r['total_breakpoints'])
   except (ValueError,TypeError,KeyError):bad.append(dict(chrom=chrom,line=line));continue
   counts[key][0]+=n;counts[key][1]+=total;global_counts[key][0]+=n;global_counts[key][1]+=total
 bychrom.extend(m.add_chrom(summarize(counts,chrom),chrom))
 print('Boundary trace audit',chrom,flush=True)
genome=summarize(global_counts,'genomewide')
assert all(r['null_iterations']==1000 for r in genome+bychrom if r['cna_type']=='all')
m.write_tsv(a.out/'cna_null_boundary_complete_genomewide.tsv',genome)
m.write_tsv(a.out/'cna_null_boundary_complete_by_chrom.tsv',bychrom)
(a.out/'cna_boundary_trace_completeness.json').write_text(json.dumps(dict(plotted_all_CNA_intervals_have_1000_complete_iterations=True,malformed_source_rows=bad,incomplete_secondary_cells=excluded),indent=2)+'\n')
print('Incomplete secondary cells',len(excluded),'malformed rows',len(bad),flush=True)
