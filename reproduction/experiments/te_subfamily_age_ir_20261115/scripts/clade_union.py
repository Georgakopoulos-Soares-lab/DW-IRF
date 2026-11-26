import csv,gzip,re
from collections import defaultdict
import pandas as pd
from base import ROOT,G,O,CS,ARM,bed,intersect,merge,bp
cop=defaultdict(lambda:defaultdict(list))
with gzip.open(O/'copy_inventory.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  lab,fam=r['subfamily'],r['family'];tags=[fam]
  if fam=='L1' and (lab=='L1HS' or re.fullmatch(r'L1PA[2-6]',lab)):tags+=['L1HS/PA2–6']
  if fam=='L1' and re.fullmatch(r'L1PA(?:[7-9]|1[0-6])',lab):tags+=['L1PA7–16']
  if fam=='Alu' and re.match('Alu[JSY]',lab):tags+=[lab[:4]]
  if fam=='L1' and float(r['consensus_fraction'])>=.8:tags+=['L1_preserved']
  if fam=='L1' and int(r['bp'])>=4800:tags+=['L1_length_ge4800']
  blocks=[tuple(map(int,x.split(':'))) for x in r['blocks'].split(',')]
  for t in tags:cop[r['chrom']][t].extend(blocks)
A=bed(ARM); L=bed(O/'long_spacer_arm_union.bed'); CS=bed(CS)
u=pd.read_csv(O/'universe.tsv',sep='\t');rows=[]
for c,ts in cop.items():
 for t,blocks in ts.items():
  merged=merge(blocks)
  for label,mask in [('all_spacers',A[c]),('gap_ge_10kb',L[c])]:
   for scope,censat in [('all',[]),('non_censat',CS.get(c,[]))]:
    inside=intersect(merged,mask);r=u.query("chrom==@c and context==@scope and spacer_set==@label").iloc[0]
    rows.append(dict(chrom=c,group=t,spacer_set=label,scope=scope,annotation_bp=bp(merged)-bp(intersect(merged,censat)),overlap_bp=bp(inside)-bp(intersect(inside,censat)),genome_bp=r.genome_bp,arm_bp=r.arm_bp))
# Some groups can be absent from a chromosome; use full selected universe, not just chromosomes represented by the annotation.
d=pd.DataFrame(rows);pool=[]
for universe,keep in [('all_primary',u.chrom.unique()),('autosomes',[c for c in u.chrom.unique() if c not in ('chrX','chrY')]),('sex',['chrX','chrY'])]:
 for (scope,label),z in d[d.chrom.isin(keep)].groupby(['scope','spacer_set']):
  totals=u.query('context==@scope and spacer_set==@label and chrom in @keep')[['arm_bp','genome_bp']].sum()
  for t,a in z.groupby('group'):
   D,N=a[['annotation_bp','overlap_bp']].sum();Ab,Gb=totals
   pool.append(dict(universe=universe,scope=scope,spacer_set=label,group=t,annotation_bp=D,overlap_bp=N,arm_bp=Ab,genome_bp=Gb,fold=N/D/(Ab/Gb),arm_share=N/Ab))
pd.DataFrame(pool).to_csv(O/'clade_enrichment.tsv',sep='\t',index=False)
