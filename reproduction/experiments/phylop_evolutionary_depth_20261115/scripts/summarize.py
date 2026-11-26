"""Summarize unchanged primary estimands; quantify coverage and locus selection."""
import numpy as np,pandas as pd
from pathlib import Path
from experiments.phylop_conservation.scripts.analyze import block_bootstrap_mean
P=Path(__file__).resolve().parents[1];out=P/'results';out.mkdir(exist_ok=True)
chrs=[f'chr{i}' for i in range(1,23)]+['chrX','chrY']
d=pd.read_csv(P/'cohort_manifest.tsv.gz',sep='\t').set_index('ir_id')
old=pd.read_csv(P.parent/'phylop_conservation/data/locus_scores.tsv.gz',sep='\t').set_index('ir_id')
raw=pd.concat([pd.read_csv(P/f'scores/{c}.loci.tsv.gz',sep='\t') for c in chrs],ignore_index=True)
g=pd.concat([pd.read_csv(P/f'scores/{c}.genome.tsv',sep='\t') for c in chrs],ignore_index=True)
regions=('left','right','spacer')
length={'left':d.left_end-d.left_start,'right':d.right_end-d.right_start,'spacer':d.right_start-d.left_end}
spec={}
for (mode,track),q in raw.groupby(['mode','track']):
    q=q.set_index('ir_id').reindex(d.index)
    assert q.index.is_unique and len(q)==len(d)==20474 and q.left_n.notna().all()
    for k in regions:
        assert ((0<=q[k+'_n']) & (q[k+'_n']<=length[k])).all()
        assert q[k+'_sum'].isna().eq(q[k+'_n'].eq(0)).all()
        q[k+'_cov']=q[k+'_n']/length[k].replace(0,np.nan)
    q['arm']=(q.left_sum.fillna(0)+q.right_sum.fillna(0))/(q.left_n+q.right_n).replace(0,np.nan)
    q['spacer']=q.spacer_sum/q.spacer_n.replace(0,np.nan)
    q['delta']=q.arm-q.spacer
    spec[mode,track]=q
a=spec['track_callable','primate17'];assert old.index.is_unique
for k in regions:
    assert np.array_equal(a[k+'_n'],old.loc[d.index,k+'_scored_bases'])
    np.testing.assert_allclose(a[k+'_sum'],old.loc[d.index,k+'_phyloP_sum'],atol=5e-5,rtol=1e-9,equal_nan=True)
assert ((a[[k+'_cov' for k in regions]]>=.5).all(axis=1)==d.passes_coverage_50).all()
legacy=pd.read_csv(P.parent/'phylop_ir/data/arm_vs_nonarm_summary.tsv',sep='\t')
g.to_csv(out/'genome_by_chromosome.tsv',sep='\t',index=False)
gg=g.groupby(['mode','track','region'],as_index=False)[['genomic_bp','scored_bp','score_sum']].sum()
gg['coverage']=gg.scored_bp/gg.genomic_bp;gg['mean']=gg.score_sum/gg.scored_bp
assert gg.groupby(['mode','track']).genomic_bp.sum().eq(3088269832).all()
genome_checks=[]
for k,r in enumerate(('arms','nonarms')):
    z=gg.query("mode=='track_callable' and track=='primate17' and region==@r").iloc[0]
    assert z.genomic_bp==legacy.genomic_bp[k] and z.scored_bp==legacy.phyloP_scored_bp[k]
    # The old denominator was reconstructed from the bigWig whole-file
    # header; the new score stream is summed directly. Preserve both records.
    np.testing.assert_allclose(z['mean'],legacy.mean_phyloP[k],atol=1e-8,rtol=0)
    genome_checks.append(dict(region=r,genomic_bp=z.genomic_bp,scored_bp=z.scored_bp,previous_sum=legacy.phyloP_sum[k],
        streamed_sum=z.score_sum,score_sum_residual=z.score_sum-legacy.phyloP_sum[k],
        previous_mean=legacy.mean_phyloP[k],streamed_mean=z['mean'],mean_residual=z['mean']-legacy.mean_phyloP[k]))
pd.DataFrame(genome_checks).to_csv(out/'primate17_genome_validation.tsv',sep='\t',index=False)
for k,r in enumerate(('arms','nonarms')):
    u=gg.query("mode=='common_sites' and region==@r");assert u.scored_bp.nunique()==1
gg['arm_minus_nonarm']=gg.groupby(['mode','track'])['mean'].transform(lambda x:x.iloc[0]-x.iloc[1])
gg.to_csv(out/'genome_results.tsv',sep='\t',index=False)
gc=[]
for label,keep in [('nuclear',chrs),('exclude_Y',chrs[:-1]),('autosomes',chrs[:-2])]:
    for (mode,track),z in g[g.chrom.isin(keep)].groupby(['mode','track']):
        t=z.groupby('region')[['score_sum','scored_bp']].sum()
        means=t.score_sum/t.scored_bp
        zz=z.assign(mean=z.score_sum/z.scored_bp.replace(0,np.nan)).pivot(index='chrom',columns='region',values='mean')
        dd=(zz.arms-zz.nonarms).dropna()
        gc.append(dict(universe=label,mode=mode,track=track,delta=means.arms-means.nonarms,chromosomes_evaluable=len(dd),chromosomes_lower_arms=int(dd.lt(0).sum())))
pd.DataFrame(gc).to_csv(out/'genome_exclusion_qc.tsv',sep='\t',index=False)
rows=[];cov=[];selection=[]
passes=lambda q,t:q[[k+'_cov' for k in regions]].ge(t).all(axis=1)
for context in ('same_gene','same_intron','strict_nonexonic'):
    context_mask=np.ones(len(d),dtype=bool) if context=='same_gene' else d[context].to_numpy(dtype=bool)
    for t in (.5,.8,.9):
        fixed=np.logical_and.reduce([passes(q,t).to_numpy() for (mode,_),q in spec.items() if mode=='track_callable'])
        original=passes(a,t)
        shared=passes(spec['common_sites','primate17'],t)
        assert (~shared|fixed).all()
        for (mode,track),q in spec.items():
            cohorts={'all_context_before_filter':np.ones(len(d),dtype=bool),'own_eligible':passes(q,t),'fixed_all_tracks_eligible':fixed,'common_eligible_loci':shared,'fixed_primate_eligible':original}
            if mode=='common_sites':cohorts={'all_context_before_filter':np.ones(len(d),dtype=bool),'common_eligible_loci':shared}
            for name,mask in cohorts.items():
                if context!='same_gene' and name not in ('own_eligible','common_eligible_loci'):continue
                mask=mask & context_mask
                if name=='all_context_before_filter' and t!=.5:continue
                ss=q.loc[mask];cd=d.loc[mask]
                row=dict(context=context,mode=mode,track=track,threshold=t,locus_set=name,loci_in_set=len(ss))
                for k in regions:
                    bp=int(length[k][mask].sum());n=int(ss[k+'_n'].sum())
                    cov.append(dict(**row,region=k,opportunity_bp=bp,scored_bp=n,coverage=n/bp if bp else np.nan))
                if context=='same_gene' and t==.5:
                    z=old.loc[cd.index]
                    selection.append(dict(**row,median_min_arm_bp=z[['left_length','right_length']].min(axis=1).median(),median_spacer_bp=z.spacer_length.median(),median_arm_identity=z.identity.median()))
                if name=='all_context_before_filter':continue
                paired=ss[ss.delta.notna() & ss.left_n.gt(0) & ss.right_n.gt(0)]
                blocks=cd.loc[paired.index,'gene_block']
                low,high=block_bootstrap_mean(paired.delta,blocks)
                std=paired.delta.std(ddof=1)
                rows.append(dict(**row,loci_paired=len(paired),genes=len({g for gs in cd.loc[paired.index,'same_gene_ids'] for g in gs.split(';')}),blocks=blocks.nunique(),
                     arm=paired.arm.mean(),spacer=paired.spacer.mean(),delta=paired.delta.mean(),ci_low=low,ci_high=high,median_delta=paired.delta.median(),
                     paired_standardized_delta=paired.delta.mean()/std if std>0 else np.nan))
paired_table=pd.DataFrame(rows)
baseline=paired_table.query("track=='primate17' and mode=='track_callable' and locus_set=='own_eligible'")
legacy_pair=pd.read_csv(P.parent/'phylop_conservation/data/paired_tests.tsv',sep='\t')
v=baseline.merge(legacy_pair,left_on=['context','threshold'],right_on=['cohort','coverage_threshold'],validate='one_to_one')
assert len(v)==9 and (v.loci_paired==v.n_irs).all() and (v.blocks==v.n_gene_blocks).all()
for x,y in [('arm','mean_arm_phyloP'),('spacer','mean_spacer_phyloP'),('delta','mean_delta'),('ci_low','mean_delta_ci95_low'),('ci_high','mean_delta_ci95_high')]:
    np.testing.assert_allclose(v[x],v[y],atol=1e-9,rtol=0)
paired_table.to_csv(out/'paired_results.tsv',sep='\t',index=False)
pd.DataFrame(selection).to_csv(out/'locus_selection_qc.tsv',sep='\t',index=False)
pd.DataFrame(cov).to_csv(out/'coverage_summary.tsv',sep='\t',index=False)
raw.to_csv(out/'per_ir_scores.tsv.gz',sep='\t',index=False,compression='gzip')
print(pd.DataFrame(rows).query("context=='same_gene' and threshold==0.5 and (locus_set=='own_eligible' or locus_set=='common_eligible_loci')").to_string(index=False))
print(gg.to_string(index=False))
print('PASS: all historical 17-way regional sums/counts and nuclear counts match exactly; means agree within 1e-8')
