#!/usr/bin/env python3
"""Conservative hs1->hg38 coordinate transfer for existing paired TCGA BND evidence."""
import csv,gzip,bisect,json
from pathlib import Path
from collections import defaultdict
root=Path(__file__).resolve().parents[2];out=Path(__file__).resolve().parent
rs=list(csv.DictReader(open(out/'human_all_paired_ir_loci.tsv'),delimiter='\t'));arms=defaultdict(list)
for r in rs:
 for side in ['left','right']:arms[r['chrom']].append(dict(ir_id=r['ir_id'],side=side,start=int(r[side+'_start_0based']),end=int(r[side+'_end_0based'])))
maps=defaultdict(list);chain=None
with gzip.open(root/'data/liftover/hs1ToHg38.over.chain.gz','rt') as h:
 for line in h:
  f=line.split()
  if not f:continue
  if f[0]=='chain':
   score,tname,tsize,tstrand,tstart,tend,qname,qsize,qstrand,qstart,qend,cid=f[1:];assert tstrand=='+'
   chain=dict(score=int(score),qname=qname,qsize=int(qsize),strand=qstrand,cid=cid,ts=int(tstart),qs=int(qstart),intervals=defaultdict(list),covered=defaultdict(int))
   targets=[r for r in arms.get(tname,[]) if r['start']<int(tend) and r['end']>int(tstart)]
  else:
   size=int(f[0]);ts,qs0=chain['ts'],chain['qs']
   for r in targets:
    s=max(ts,r['start']);e=min(ts+size,r['end'])
    if e<=s:continue
    if chain['strand']=='+':u,v=qs0+s-ts,qs0+e-ts
    else:u,v=chain['qsize']-(qs0+e-ts),chain['qsize']-(qs0+s-ts)
    key=r['ir_id'],r['side'];chain['intervals'][key].append((u,v));chain['covered'][key]+=e-s
   if len(f)==1:
    for r in targets:
     key=r['ir_id'],r['side'];ints=chain['intervals'][key];covered=chain['covered'][key]
     if ints and covered/(r['end']-r['start'])>=.95:maps[key].append(dict(ir_id=r['ir_id'],side=r['side'],chrom=chain['qname'],start=min(x[0] for x in ints),end=max(x[1] for x in ints),strand=chain['strand'],covered_fraction=covered/(r['end']-r['start']),chain_id=chain['cid'],chain_score=chain['score']))
   else:chain['ts']+=size+int(f[1]);chain['qs']+=size+int(f[2])
best={k:max(v,key=lambda r:(r['covered_fraction'],r['chain_score'])) for k,v in maps.items()};pairs=[]
for r in rs:
 l=best.get((r['ir_id'],'left'));t=best.get((r['ir_id'],'right'))
 if l and t and l['chrom']==t['chrom'] and l['strand']==t['strand'] and l['end']<=t['start'] or l and t and l['chrom']==t['chrom'] and l['strand']==t['strand'] and t['end']<=l['start']:pairs.append((r,l,t))
bychrom=defaultdict(list)
for r,l,t in pairs:bychrom[l['chrom']].append((r,l,t))
events=defaultdict(set);tumors=defaultdict(set)
source=root/'experiments/tcga_sv_ir_enrichment_hg38_20260910/tacc_compact_outputs/results/sv_ir_mapping.tsv'
for v in csv.DictReader(open(source),delimiter='\t'):
 if v['chrom1']!=v['chrom2']:continue
 b,c=int(v['breakpoint1']),int(v['breakpoint2'])
 for r,l,t in bychrom.get(v['chrom1'],[]):
  if l['start']<=b<=l['end'] and t['start']<=c<=t['end'] or l['start']<=c<=l['end'] and t['start']<=b<=t['end']:
   events[r['ir_id']].add((v['file_id'],v['event_index']));tumors[r['ir_id']].add(v['tumor_sample'])
result=[]
for r in rs:
 l=best.get((r['ir_id'],'left'));t=best.get((r['ir_id'],'right'));usable=any(x['ir_id']==r['ir_id'] for x,_,_ in pairs)
 result.append(dict(ir_id=r['ir_id'],both_arms_lifted_ge95pct=usable,n_existing_paired_BND_callset_events=len(events[r['ir_id']]) if usable else '',n_tcga_tumors=len(tumors[r['ir_id']]) if usable else '',hg38_left=json.dumps(l,sort_keys=True) if l else '',hg38_right=json.dumps(t,sort_keys=True) if t else '',interpretation='Generic paired BND support; no inversion classification; event counts retain separate callsets'))
with open(out/'tcga_paired_bnd_support.tsv','w') as h:
 w=csv.DictWriter(h,fieldnames=list(result[0]),delimiter='\t');w.writeheader();w.writerows(result)
print('both arm transfers',len(pairs),'loci with existing paired BND support',sum(bool(v) for v in tumors.values()))
for i,r in enumerate(rs,1):
 if tumors[r['ir_id']]:print(f'C{i:03d}',r['ir_id'],len(tumors[r['ir_id']]),len(events[r['ir_id']]))
