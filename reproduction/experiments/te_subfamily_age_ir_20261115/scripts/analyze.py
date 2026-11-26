import numpy as np,pandas as pd,re
from scipy.stats import rankdata,spearmanr
from base import O,ROOT
rng=np.random.default_rng(20261115)
c=pd.read_csv(O/'copy_inventory.tsv.gz',sep='\t',usecols=lambda k:k!='blocks')
c['fraction']=c.arm_bp/c.bp
c['long_fraction']=c.long_arm_bp/c.bp
c['preserved']=c.consensus_fraction>=.8
c['ge_1kb']=c.bp>=1000
c['ge_4800']=c.bp>=4800
c['hit']=c.arm_bp>0
c['long_hit']=c.long_arm_bp>0
keys=['family','subfamily']
def save(d,name):d.to_csv(O/f'{name}.tsv',sep='\t',index=False,na_rep='NA')
i=c.groupby(keys).agg(annotated_copy_records=('bp','size'),annotated_bp_nonunique=('bp','sum'),mean_copy_bp=('bp','mean'),median_copy_bp=('bp','median'),q25_bp=('bp',lambda x:x.quantile(.25)),q75_bp=('bp',lambda x:x.quantile(.75)),mean_divergence_pct=('divergence_pct','mean'),median_divergence_pct=('divergence_pct','median'),median_consensus_fraction=('consensus_fraction','median'),preserved_fraction=('preserved','mean'),length_ge_1kb_fraction=('ge_1kb','mean'),length_ge_4800_fraction=('ge_4800','mean'),n_chromosomes=('chrom','nunique'),copy_hits=('hit','sum'),long_copy_hits=('long_hit','sum'),mean_copy_overlap=('fraction','mean'),median_copy_overlap=('fraction','median'),q25_copy_overlap=('fraction',lambda x:x.quantile(.25)),q75_copy_overlap=('fraction',lambda x:x.quantile(.75))).reset_index()
b=pd.read_csv(O/'subfamily_by_chromosome.tsv',sep='\t');u=pd.read_csv(O/'universe.tsv',sep='\t')
iu=b.query("context=='all' and spacer_set=='all_spacers'").groupby(keys,as_index=False).annotation_bp.sum()
save(i.merge(iu,on=keys,validate='one_to_one'),'subfamily_inventory')
save(c.groupby(keys+['chrom']).agg(n=('bp','size'),annotated_bp_nonunique=('bp','sum'),scored_hit_records=('hit','sum')).reset_index(),'copy_distribution_by_chromosome')
a=[]
for r in i.itertuples():
 n=(1 if r.subfamily=='L1HS' else int(r.subfamily[4:]) if re.fullmatch(r'L1PA(?:[2-9]|1[0-6])',r.subfamily) else np.nan) if r.family=='L1' else {'J':1,'S':2,'Y':3}.get(r.subfamily[3:4],np.nan)
 src='https://genome.cshlp.org/content/16/1/78' if r.family=='L1' else 'https://biosci-batzerlab.lsu.edu/Publications/Batzer%20et%20al.%201996%20J%20Molecular%20Evolution%20%28nomenclature%29.pdf'
 a.append(dict(family=r.family,subfamily=r.subfamily,ordinal=n,ordering=('younger_to_older' if r.family=='L1' else 'older_to_younger'),verified_absolute_age_Myr={1:3.1,2:7.6,4:18.0,16:79.7}.get(n,np.nan) if r.family=='L1' else np.nan,age_range_Myr={1:'2.3–3.9',2:'5.6–9.6',4:'13.2–22.8',16:'58.4–100.9'}.get(n,'') if r.family=='L1' else '',age_source=src if np.isfinite(n) else '',definition=('L1HS mapped to historical L1PA1; relative PA lineage, not equal time increments' if r.family=='L1' else 'major Alu lineage only; no within-lineage ordering') if np.isfinite(n) else 'not assigned'))
ages=pd.DataFrame(a);ages.to_csv(O.parent/'subfamily_age_manifest.tsv',sep='\t',index=False,na_rep='NA')
b=b.merge(ages[keys+['ordinal']],on=keys)
chrom=list(u.chrom.unique())
def agg(x,us):
 q=x.groupby(keys+['context','spacer_set'],as_index=False)[['annotation_bp','overlap_bp']].sum()
 h=us.groupby(['context','spacer_set'],as_index=False)[['arm_bp','genome_bp']].sum()
 q=q.merge(h,on=['context','spacer_set']);q['overlap_fraction']=q.overlap_bp/q.annotation_bp;q['fold']=q.overlap_fraction/(q.arm_bp/q.genome_bp);q['fraction_arm_union']=q.overlap_bp/q.arm_bp
 return q
en=[]
for label,chs in [('all_primary',chrom),('autosomes',[x for x in chrom if x not in ['chrX','chrY']]),('sex',['chrX','chrY'])]:
 z=agg(b[b.chrom.isin(chs)],u[u.chrom.isin(chs)]);z['universe']=label;en.append(z)
en=pd.concat(en,ignore_index=True);save(en,'subfamily_arm_enrichment')
save(en.query("universe!='all_primary' or context!='all' or spacer_set!='all_spacers'"),'sensitivity_results')
# Resample whole chromosomes; rank every named L1 subfamily once, no copy P values.
tr=[]
for universe,chrs in [('all_primary',chrom),('autosomes',[x for x in chrom if x not in ('chrX','chrY')])]:
 for context in ['all','non_censat','sd','non_sd']:
  for spacer in ['all_spacers','gap_ge_10kb']:
   f=b.query("context==@context and spacer_set==@spacer and family=='L1' and ordinal==ordinal")
   norm=en.query("universe==@universe and context==@context and spacer_set==@spacer and family=='L1'").set_index('subfamily')
   labs=ages.query("family=='L1' and ordinal==ordinal").sort_values('ordinal')
   labs=labs[labs.subfamily.isin(norm.index)&labs.subfamily.map(norm.annotation_bp).ge(10000)]
   A=f.pivot(index='chrom',columns='subfamily',values='annotation_bp').reindex(index=chrs,columns=labs.subfamily).fillna(0).to_numpy()
   J=f.pivot(index='chrom',columns='subfamily',values='overlap_bp').reindex(index=chrs,columns=labs.subfamily).fillna(0).to_numpy()
   w=rng.multinomial(len(chrs),[1/len(chrs)]*len(chrs),size=5000)
   with np.errstate(invalid='ignore',divide='ignore'):D=(w@J)/(w@A)
   D=D[np.isfinite(D).all(axis=1)]
   values=J.sum(axis=0)/A.sum(axis=0);age=labs.ordinal.to_numpy()
   rho=spearmanr(age,values).statistic
   # All ordered labels unique; uncertainty reflects chromosomal variation only.
   rd=rankdata(D,axis=1); rd-=rd.mean(axis=1,keepdims=True); ra=rankdata(age); ra-=ra.mean(); v=(rd@ra)/(np.linalg.norm(rd,axis=1)*np.linalg.norm(ra))
   loo=[spearmanr(np.delete(age,j),np.delete(values,j)).statistic for j in range(len(age))]
   tr.append(dict(family='L1',universe=universe,context=context,spacer_set=spacer,n_subfamilies=len(age),chromosome_bootstrap_draws=len(v),spearman_age_vs_base_overlap=rho,ci_low=np.nanquantile(v,.025),ci_high=np.nanquantile(v,.975),loo_min=min(loo),loo_max=max(loo)))
save(pd.DataFrame(tr),'age_trend_results')
# Alu broad clades use a merged union per clade (formed below by genomic block merge),
# not summing subfamily coverage; first report copy-level clade statistics.
c['age_group']=np.where(c.family.eq('Alu')&c.subfamily.str.match('Alu[JSY]'),c.subfamily.str[:4],'')
save(c[c.age_group.ne('')].groupby('age_group').agg(copy_n=('bp','size'),median_length=('bp','median'),mean_divergence=('divergence_pct','mean'),mean_copy_overlap=('fraction','mean'),fraction_copy_hit=('hit','mean'),long_copy_hit=('long_hit','mean'),length_ge1kb=('ge_1kb','sum')).reset_index(),'alu_clade_copy_results')
q=pd.read_csv(O/'adjustment_cells.tsv',sep='\t')
outputs=[]
for fam,one,two in [('L1','recent_PA2_6','older_PA7_16'),('Alu','AluY','AluJ'),('Alu','AluY','AluS')]:
 f=q[(q.family==fam)&q.age_group.isin([one,two])]
 totals=f.groupby('age_group').copies.sum()
 for bins in [[],['chrom'],['chrom','length_bin'],['chrom','length_bin','div_bin','censat','sd']]:
  # Keep chromosome for block uncertainty throughout; marginal raw comparison uses original mix.
  v=f.groupby(['chrom',*([k for k in bins if k!='chrom']),'age_group'])[['copies','sum_copy_fraction','overlap_copies']].sum().unstack(fill_value=0)
  a,bn=v['copies'][one],v['copies'][two]
  if bins:
   ok=a.gt(0)&bn.gt(0);w=(a*bn/(a+bn)).where(ok,0)
   d=(v.sum_copy_fraction[one]/a-v.sum_copy_fraction[two]/bn).where(ok,0)
   ch=pd.DataFrame(dict(n=w*d,d=w)).groupby(level=0).sum().reindex(chrom,fill_value=0)
   picks=rng.multinomial(len(chrom),[1/len(chrom)]*len(chrom),size=5000);boot=(picks@ch.n)/(picks@ch.d);est=ch.n.sum()/ch.d.sum()
  else:
   draws=rng.multinomial(len(chrom),[1/len(chrom)]*len(chrom),size=5000)
   A=a.reindex(chrom,fill_value=0);B=bn.reindex(chrom,fill_value=0);x=v.sum_copy_fraction[one].reindex(chrom,fill_value=0);y=v.sum_copy_fraction[two].reindex(chrom,fill_value=0)
   est=x.sum()/A.sum()-y.sum()/B.sum();boot=(draws@x)/(draws@A)-(draws@y)/(draws@B);ok=a.ge(0)
  outputs.append(dict(family=fam,group1=one,group2=two,match=';'.join(bins) or 'unadjusted',difference_mean_annotated_copy_fraction=est,ci_low=np.nanquantile(boot,.025),ci_high=np.nanquantile(boot,.975),n1=totals[one],n2=totals[two],n1_common=a[ok].sum(),n2_common=bn[ok].sum()))
save(pd.DataFrame(outputs),'copy_age_adjustment.tsv'.removesuffix('.tsv'))
