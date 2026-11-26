import gzip,csv,math
from collections import defaultdict
from pathlib import Path
import pandas as pd,numpy as np
from base import O,ROOT,Index,intersect,merge,bp,parse
assert merge([(2,8),(4,5),(8,9),(0,1)])==[(0,1),(2,9)]
assert Index([(0,1),(2,9)]).count(1,8)==6
assert intersect([(0,3),(5,10)],[(1,7)])==[(1,3),(5,7)]
fixture='chr1\t100\t140\tAluJo#SINE/Alu\t1\t+\t0\t0\t0\t1\t20\t0\t10\t100 2.0 0.0 0.0 chr1 101 120 (1000) + AluJo SINE/Alu 1 20 (280) 10 ,100 3.0 0.0 0.0 chr1 131 140 (980) + AluJb SINE/Alu 11 20 (280) 10 *'
p=list(parse(fixture));assert [(a[0],a[2]) for a in p]==[('AluJo',[(100,120)]),('AluJb',[(130,140)])]
u=pd.read_csv(O/'universe.tsv',sep='\t')
s=u.groupby(['context','spacer_set']).sum(numeric_only=True)
assert s.loc[('all','all_spacers'),'genome_bp']==3117275501
assert s.loc[('all','all_spacers'),'arm_bp']==474577610
assert s.loc[('all','gap_ge_10kb'),'arm_bp']==472103965
assert np.array_equal(s.loc['sd'].to_numpy()+s.loc['non_sd'].to_numpy(),s.loc['all'].to_numpy())
b=pd.read_csv(O/'subfamily_arm_enrichment.tsv',sep='\t')
assert b.overlap_bp.le(b.annotation_bp).all() and b.overlap_bp.le(b.arm_bp).all()
c=pd.read_csv(O/'clade_enrichment.tsv',sep='\t')
prior=pd.read_csv(ROOT/'experiments/paper_enrichment_analysis_20260909/results/hs1_ir_repeat_enrichment.tsv',sep='\t')
v=c.query("scope=='all' and spacer_set=='all_spacers' and universe=='all_primary'").set_index('group')
for fam,class_ in [('L1','LINE'),('Alu','SINE')]:
 old=prior[prior.annotation.eq(f'family_{class_}__{fam}')].iloc[0]
 print(fam,'old/new enrichment',old.fold_enrichment,v.loc[fam,'fold'])
 assert abs(old.fold_enrichment-v.loc[fam,'fold'])<.015
seq=pd.read_csv(O/'sequence_validated_pair_sample.tsv.gz',sep='\t')
a=seq[seq.result=='supported'].copy()
need=defaultdict(list);data=defaultdict(list)
for r in a.itertuples():
 for k in (1,2):
  key=(r.chrom,r.best_shared_te_subfamily,str(int(getattr(r,f'copy{k}_id'))))
  need[key].append((int(getattr(r,f'seq{k}_start')),int(getattr(r,f'seq{k}_end'))))
with gzip.open(O/'copy_inventory.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  k=r['chrom'],r['subfamily'],r['rmsk_id']
  if k in need:data[k].append(r)
rows=[]
for r in a.itertuples():
 d=dict(ir_id=r.ir_id,chrom=r.chrom,label=r.best_shared_te_subfamily)
 hits=[]
 for h in r.paf.split('|'):
  z=h.split(); nt=int(z[8])-int(z[7]);nq=int(z[3])-int(z[2]);i=int(z[9])/int(z[10])
  if z[4]=='-' and min(nt,nq)>=1000 and i>=.8:hits.append((min(nt,nq),i,nt,nq,z))
 _,_,u,v,z=max(hits,key=lambda x:(x[0],x[1],x[0]/(r.seq1_end-r.seq1_start),x[0]/(r.seq2_end-r.seq2_start)))
 for k,al in [(1,u),(2,v)]:
  key=r.chrom,r.best_shared_te_subfamily,str(int(getattr(r,f'copy{k}_id')))
  lo,hi=int(getattr(r,f'seq{k}_start')),int(getattr(r,f'seq{k}_end'))
  candidates=[q for q in data[key] if any(x<=lo<hi<=y for x,y in [tuple(map(int,b.split(':'))) for b in q['blocks'].split(',')])]
  assert len(candidates)==1,(key,lo,hi)
  copy=candidates[0];d[f'copy{k}_annotated_bp']=int(copy['bp']);d[f'copy{k}_homologous_alignment_span_bp']=al;d[f'copy{k}_aligned_span_fraction']=al/int(copy['bp'])
 rows.append(d)
h=pd.DataFrame(rows);h.to_csv(O/'te_alignment_copy_coverage.tsv',sep='\t',index=False)
o=pd.read_csv(O/'opportunity_sequence_summary.tsv',sep='\t')
raw=pd.read_csv(O/'pair_opportunity_results.tsv',sep='\t')
tot=raw.groupby(['subfamily','orientation']).geometry_opportunities.sum().sort_index()
assert o.set_index(['subfamily','orientation']).geometry_opportunities.sort_index().equals(tot)
assert (o.sampled==32).all() and len(o)==30
assert len(seq)==550 and len(h)==234
print('Median annotated copy aligned fractions',h[['copy1_aligned_span_fraction','copy2_aligned_span_fraction']].median().tolist())
print('PASS: fragment/coordinate fixtures, absolute universes and SD partition, family comparability, copy containment, opportunity denominators')
