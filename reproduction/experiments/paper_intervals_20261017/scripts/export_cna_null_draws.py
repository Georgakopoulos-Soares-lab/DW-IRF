#!/usr/bin/env python3
"""Export the full existing primary circular null; no resimulation or bootstrap."""
import argparse,csv,subprocess,json
from collections import defaultdict
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
counts=defaultdict(lambda:[0,0]);stats=defaultdict(lambda:[0,0,0,0]);hist=defaultdict(lambda:defaultdict(int))
def rows(path):
 proc=subprocess.Popen(['awk','-F','\t','$2=="circular_shift_null" && $5=="all" && $6=="all_lengths" {print}',str(path)],stdout=subprocess.PIPE,text=True)
 yield from (l.rstrip().split('\t') for l in proc.stdout)
 assert proc.wait()==0,path
for chrom in [f'chr{i}' for i in range(1,23)]+['chrX','chrY']:
 root=a.source/'results/by_chrom'
 for f in rows(root/(chrom+'.breakpoint_counts.tsv')):
  k=(int(f[2]),f[6]);counts[k][0]+=int(f[7]);counts[k][1]+=int(f[8])
 for f in rows(root/(chrom+'.homologous_offset_stats.tsv')):
  for j in range(4):stats[int(f[2])][j]+=int(f[6+j])
 for f in rows(root/(chrom+'.homologous_offset_hist.tsv')):hist[int(f[2])][int(round(float(f[6])*100))]+=int(f[8])
 print('Exported',chrom,flush=True)
assert len(stats)==1000 and len(hist)==1000 and len(counts)==5000
out=[]
for (it,metric),(n,total) in sorted(counts.items()):out.append(dict(null_model='circular_shift_null',iteration=it,cna_type='all',length_stratum='all_lengths',metric=metric,null_value=n/total,numerator=n,denominator=total))
for it,(n,c05,c10,c20) in sorted(stats.items()):
 assert sum(hist[it].values())==n
 running=0;median=None
 for b in range(100):
  running+=hist[it].get(b,0)
  if running>=(n+1)/2:median=(b+.5)/100;break
 assert median is not None
 for metric,num,val in [('median_d_homology','',median),('fraction_d_le_0.05',c05,c05/n),('fraction_d_le_0.10',c10,c10/n),('fraction_d_le_0.20',c20,c20/n)]:out.append(dict(null_model='circular_shift_null',iteration=it,cna_type='all',length_stratum='all_lengths',metric=metric,null_value=val,numerator=num,denominator=n))
a.output.parent.mkdir(parents=True,exist_ok=True)
with open(a.output,'w') as f:
 w=csv.DictWriter(f,fieldnames=out[0],delimiter='\t');w.writeheader();w.writerows(out)
print('Exported',len(out),'null statistics')
