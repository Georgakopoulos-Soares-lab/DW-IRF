import pandas as pd,numpy as np
from scipy.stats import spearmanr
from base import O
a=pd.read_csv(O/'sequence_validated_pair_sample.tsv.gz',sep='\t')
o=pd.read_csv(O/'opportunity_sequence_sample.tsv.gz',sep='\t')
m=pd.read_csv(O/'opportunity_catalogue_matches.tsv',sep='\t').set_index('draw_id')
def interval(k,n):
 p=k/n;z=1.959964;q=z*z/n;d=z*np.sqrt(p*(1-p)/n+q/(4*n));return (p+q/2-d)/(1+q),(p+q/2+d)/(1+q)
rows=[]
for lab,z in a[~a.group.str.startswith('Alu')].groupby('group'):
 ok=z[z.result=='supported'];n=len(z);k=len(ok)
 rows.append(dict(subfamily=lab,frame_loci=z.sampling_stratum_N.iloc[0],sampled=n,supported=k,share=k/n,lo=interval(k,n)[0],hi=interval(k,n)[1],distinct_sequence_supported_copy_pairs=len(ok.drop_duplicates(['chrom','copy1_id','copy2_id'])),median_aligned_bp=ok.aligned_min_bp.median(),median_pair_alignment_identity=ok.sequence_identity.median(),median_catalogue_identity=ok.identity.median(),median_catalogue_spacer=ok.spacer_len.median(),
    median_annotated_copy_fraction1=ok.copy1_annotated_fraction.median(),median_annotated_copy_fraction2=ok.copy2_annotated_fraction.median()))
x=pd.DataFrame(rows);x.to_csv(O/'sequence_pair_summary.tsv',sep='\t',index=False,na_rep='NA')
o['catalogue_hits']=o.index.to_series().map(m.catalogue_coordinate_matches)
rows=[]
for (lab,ori),z in o.groupby(['subfamily','orientation']):
 n=len(z);k=z.result.eq('supported').sum();lo,hi=interval(k,n)
 rows.append(dict(subfamily=lab,orientation=ori,geometry_opportunities=z.full_frame_N.iloc[0],sampled=n,n_sequence_supported=k,sequence_fraction=k/n,lo=lo,hi=hi,n_catalogue_checked=z.catalogue_hits.notna().sum(),n_catalogue_coordinate_supported=z.catalogue_hits.gt(0).sum()))
y=pd.DataFrame(rows);y.to_csv(O/'opportunity_sequence_summary.tsv',sep='\t',index=False)
age=lambda n:1 if n=='L1HS' else int(n[4:])
for d,group,value in [(x,'subfamily','share'),(y.query("orientation=='inverted'"),'subfamily','sequence_fraction'),(y.query("orientation=='direct'"),'subfamily','sequence_fraction')]:
 print(value,spearmanr(d[group].map(age),d[value]).statistic)
for d,v in [(x,'supported'),(y,'n_sequence_supported')]:
 d=d.copy();d['age_group']=np.where(d.subfamily.map(age)<=6,'HS/PA2–6','PA7–16')
 print(d.groupby(['age_group']+(['orientation'] if 'orientation' in d else []))[[v,'sampled']].sum())
print(y.groupby('orientation')[['geometry_opportunities','sampled','n_sequence_supported','n_catalogue_checked','n_catalogue_coordinate_supported']].sum())
print('Sample held-out orientation/coordinate links are not a direct-repeat detection comparison.')
y['age_group']=np.where(y.subfamily.map(age)<=6,'HS/PA2–6','PA7–16')
g=[]
for (label,ori),z in y.groupby(['age_group','orientation']):
 w=z.geometry_opportunities/z.geometry_opportunities.sum()
 frac=float(w@z.sequence_fraction)
 g.append(dict(age_group=label,orientation=ori,opportunities=z.geometry_opportunities.sum(),sampled=z.sampled.sum(),supported=z.n_sequence_supported.sum(),design_weighted_sequence_support=frac,
  n_catalogue_checked=z.n_catalogue_checked.sum(),n_catalogue_coordinate_supported=z.n_catalogue_coordinate_supported.sum()))
pd.DataFrame(g).to_csv(O/'opportunity_age_summary.tsv',sep='\t',index=False)
