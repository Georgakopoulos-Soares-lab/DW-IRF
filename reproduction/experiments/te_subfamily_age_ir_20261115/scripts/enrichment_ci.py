"""Whole-chromosome uncertainty for the primary unique-base contrasts."""
import numpy as np,pandas as pd
from base import O
u=pd.read_csv(O/'universe.tsv',sep='\t').query("context=='all' and spacer_set=='all_spacers'").set_index('chrom')
d=pd.read_csv(O/'subfamily_by_chromosome.tsv',sep='\t').query("context=='all' and spacer_set=='all_spacers'")
r=np.random.default_rng(20261115); rows=[]
for scope,uu in [('all_primary',u),('autosomes',u.drop(index=['chrX','chrY']))]:
 n=len(uu);w=r.multinomial(n,np.full(n,1/n),size=5000);baseline=(w@uu.arm_bp)/(w@uu.genome_bp)
 for (family,lab),s in d.groupby(['family','subfamily']):
  z=s.set_index('chrom').reindex(uu.index).fillna(0)
  den=w@z.annotation_bp;num=w@z.overlap_bp;mask=(den>0)&(baseline>0)
  if not mask.any():continue
  f=(num[mask]/den[mask])/baseline[mask]
  rows.append(dict(universe=scope,family=family,subfamily=lab,n_chromosomes_with_annotation=int(z.annotation_bp.gt(0).sum()),draws_with_nonzero_annotation=len(f),ci_low=np.quantile(f,.025),ci_high=np.quantile(f,.975)))
pd.DataFrame(rows).to_csv(O/'subfamily_enrichment_chromosome_ci.tsv',sep='\t',index=False)
