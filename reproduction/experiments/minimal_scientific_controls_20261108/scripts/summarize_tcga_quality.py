"""Aggregate sparse QC counts with the original callset-within-tumor estimator."""
import argparse,csv,json,ast
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np
import pandas as pd

GROUPS=['all','same_sign','opposite_sign']

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--work',type=Path,required=True);ap.add_argument('--iterations',type=int,default=200);a=ap.parse_args()
 q=a.work/'tcga';out=a.work/'results';out.mkdir(exist_ok=True)
 den=pd.read_csv(q/'callset_denominators.tsv',sep='\t').sort_values('callset_index')
 assert list(den.callset_index)==list(range(6636))
 counts=np.zeros((a.iterations+1,6636,2,3),dtype=np.uint32);observed=[];finished=[]
 for path in sorted((q/'counts').glob('*.tsv')):
  chrom=path.stem;finished.append(chrom)
  for r in csv.DictReader(path.open(),delimiter='\t'):
   it,cs,g=int(r['iteration']),int(r['callset_index']),int(r['orientation_group'])
   counts[it,cs,0,g]+=int(r['original_positive']);counts[it,cs,1,g]+=int(r['high_quality_positive'])
  observed.append(pd.read_csv(q/'observed'/f'{chrom}.tsv',sep='\t'))
 assert set(finished)=={f'chr{i}' for i in range(1,23)}|{'chrX','chrY'}
 obs=pd.concat(observed,ignore_index=True);assert len(obs)==31706 and obs.event_index.is_unique
 tumors=den.tumor_index.to_numpy(int);nt=1+tumors.max();rows=[];drawrows=[]
 for si,label in enumerate(['original','high_quality','original_on_quality_evaluable_callsets']):
  for g,group in enumerate(GROUPS):
   source=1 if si==1 else 0
   denominator=den.iloc[:,2+source*3+g].to_numpy(float)
   valid=denominator>0
   if si==2:valid&=den.iloc[:,5+g].to_numpy()>0
   ncs=np.bincount(tumors,weights=valid,minlength=nt);tv=ncs>0;ntv=int(tv.sum())
   csweight=np.divide(1.,denominator,out=np.zeros(len(den)),where=valid)
   csweight/=np.maximum(ncs[tumors],1);csweight/=ntv
   values=counts[:,:,source,g]@csweight
   null=values[1:];nm=float(null.mean());p=(1+np.sum(null>=values[0]))/(1+len(null))
   per=np.bincount(tumors,weights=np.divide(counts[0,:,source,g],denominator,out=np.zeros(len(den)),where=valid),minlength=nt)
   per=np.divide(per,ncs,out=np.full(nt,np.nan),where=ncs>0)[tv]
   rng=np.random.default_rng(20261108+si*10+g);boots=[]
   for _ in range(50):boots.extend(per[rng.integers(0,ntv,size=(100,ntv))].mean(axis=1)/nm if nm else np.full(100,np.nan))
   lo,hi=np.nanquantile(boots,[.025,.975]) if nm else (np.nan,np.nan)
   pooled=int(counts[0,valid,source,g].sum());dn=int(denominator[valid].sum())
   rows.append(dict(cohort=label,orientation_group=group,evaluable_callsets=int(valid.sum()),evaluable_tumors=ntv,
      observed_pooled_positive=pooled,observed_pooled_total=dn,observed_tumor_weighted_fraction=float(values[0]),
      null_mean=nm,null_reference_p025=float(np.quantile(null,.025)),null_reference_p975=float(np.quantile(null,.975)),
      null_mean_mc_se=float(null.std(ddof=1)/np.sqrt(len(null))),enrichment=float(values[0]/nm) if nm else np.nan,
      ratio_ci95_low=lo,ratio_ci95_high=hi,ratio_ci_method='5000 tumor-block bootstrap, fixed subset-specific null mean',
      empirical_upper_p=float(p),null_iterations=len(null),minimum_one_sided_p=1/(len(null)+1)))
   for it,v in enumerate(values):drawrows.append(dict(cohort=label,orientation_group=group,iteration=it,value=v))
 # Existing bounded-diameter geometry clustering, restricted explicitly to
 # observed paired events. No sample names, coordinates or allele identities
 # are exported in the compact recurrence summary.
 source=Path(__file__).resolve().parents[2]/'hprc_inversion_frequency_by_ir_20261104/scripts/cluster_alleles.py'
 tree=ast.parse(source.read_text());fn=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='geometry_clusters')
 ns={'np':np};exec(compile(ast.Module(body=[fn],type_ignores=[]),str(source),'exec'),ns)
 obs=obs.merge(den[['callset_index','tumor_index']],on='callset_index',validate='many_to_one')
 obs['left']=np.minimum(obs.pos1,obs.pos2);obs['right']=np.maximum(obs.pos1,obs.pos2)
 recurrence=[]
 for subset,f in [('original',obs),('high_quality',obs[obs.high_quality==1])]:
  for group,g in f.groupby('orientation_group'):
   cluster_sizes=[];cluster_tumors=[];exact_n=0
   for chrom,z in g.groupby('chrom'):
    nodes=z.groupby(['left','right'],sort=True).groups;keys=list(nodes);coords=np.asarray(keys,dtype=np.int64);exact_n+=len(keys)
    for cluster in ns['geometry_clusters'](coords,100):
     ids=[i for node in cluster['nodes'] for i in nodes[keys[node]]];members=z.loc[ids]
     cluster_sizes.append(len(members));cluster_tumors.append(members.tumor_index.nunique())
   sizes=sorted(cluster_sizes,reverse=True)
   recurrence.append(dict(cohort=subset,orientation_group=GROUPS[int(group)],paired_event_records=len(g),
      distinct_exact_coordinate_pairs=exact_n,within_tumor_exact_geometry_duplicate_records=int(g.duplicated(['tumor_index','chrom','left','right']).sum()),
      approximate_100bp_clusters=len(sizes),largest_cluster_records=sizes[0] if sizes else 0,
      top10_clusters_record_fraction=sum(sizes[:10])/len(g),maximum_distinct_tumors_per_cluster=max(cluster_tumors,default=0),
      scope='paired events only; descriptive recurrence, not evidence for independent origins or mapping artifacts'))
 pd.DataFrame(rows).to_csv(out/'tcga_sv_quality_sensitivity.tsv',sep='\t',index=False,na_rep='NA')
 pd.DataFrame(drawrows).to_csv(out/'tcga_sv_quality_null_iterations.tsv',sep='\t',index=False)
 pd.DataFrame(recurrence).to_csv(out/'tcga_sv_paired_breakpoint_recurrence.tsv',sep='\t',index=False)
 originals={r['orientation_group']:r for r in rows if r['cohort']=='original'}
 assert abs(originals['same_sign']['observed_tumor_weighted_fraction']-.2707646212475704)<1e-10
 assert abs(originals['opposite_sign']['observed_tumor_weighted_fraction']-.0002536086165278503)<1e-12
 (out/'tcga_sv_quality_validation.json').write_text(json.dumps(dict(status='PASS',chromosomes=len(finished),original_positive_records=len(obs),iterations=a.iterations,
    existing_combined_orientation_observed_fractions_reproduced=True,
    original_pass_events=2335956,aggregation='mean evaluable callset fraction within tumor, then mean across evaluable tumors',
    no_GDC_metadata_egress=True,no_new_callsets=True),indent=2)+'\n')
 print(pd.DataFrame(rows)[['cohort','orientation_group','observed_tumor_weighted_fraction','null_mean','enrichment']].to_string(index=False))

if __name__=='__main__':main()
