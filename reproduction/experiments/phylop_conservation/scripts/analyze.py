"""One representative IR is the paired observational unit; no all-IR test."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from experiments.phylop_conservation.scripts.settings import ROOT,EXP,OUT,require_batch
THRESHOLDS=[.5,.8,.9]
COHORTS=['same_gene','same_intron','strict_nonexonic']
SEED=20261031
def eligible(df,t):
    return (df[['left_coverage','right_coverage','spacer_coverage']]>=t).all(axis=1)
def gene_blocks(df):
    """Link genes that share any included IR, avoiding arbitrary isoform counts."""
    parent={}
    def find(g):
        parent.setdefault(g,g)
        if parent[g]!=g:parent[g]=find(parent[g])
        return parent[g]
    for gs in df.same_gene_ids:
        gids=gs.split(';')
        for g in gids[1:]:
            a,b=find(gids[0]),find(g)
            if a!=b:parent[max(a,b)]=min(a,b)
        find(gids[0])
    return df.same_gene_ids.map(lambda gs:find(gs.split(';')[0]))
def block_bootstrap_mean(values,blocks,nboot=10000):
    """Resample whole gene blocks; retain one equal-weight delta per IR."""
    df=pd.DataFrame(dict(value=values,block=np.asarray(blocks)))
    grouped=df.groupby('block').value.agg(['sum','count'])
    means=grouped['sum'].to_numpy();counts=grouped['count'].to_numpy();n=len(counts)
    if n<2:return np.nan,np.nan
    rng=np.random.default_rng(SEED);boot=[]
    # Bounded batches avoid nboot-by-number-of-genes memory growth.
    for start in range(0,nboot,100):
        picks=rng.integers(0,n,size=(min(100,nboot-start),n))
        boot.extend((means[picks].sum(axis=1)/counts[picks].sum(axis=1)).tolist())
    return np.quantile(boot,[.025,.975])
def paired_stats(part,cohort,t):
    d=part.delta_phyloP.to_numpy();n=len(d)
    row=dict(cohort=cohort,coverage_threshold=t,n_irs=n,role='primary' if cohort=='same_gene' and t==.5 else 'secondary' if cohort=='same_intron' and t==.5 else 'sensitivity')
    if not n:return dict(**row,status='empty; no test')
    blocks=part.gene_block
    low,high=block_bootstrap_mean(d,blocks)
    nonzero=d[d!=0];ranks=stats.rankdata(np.abs(nonzero));ranktotal=ranks.sum()
    gmeans=part.groupby('gene_block').delta_phyloP.mean()
    wp=stats.wilcoxon(d,zero_method='wilcox',alternative='two-sided',method='auto').pvalue if np.any(d!=0) and n>=10 else np.nan
    gp=stats.wilcoxon(gmeans,zero_method='wilcox',alternative='two-sided',method='auto').pvalue if np.any(gmeans!=0) and len(gmeans)>=10 else np.nan
    row.update(status='tested' if n>=10 else 'descriptive only: fewer than 10 loci',n_gene_blocks=int(blocks.nunique()),n_genes_with_any_assignment=len(set(g for s in part.same_gene_ids for g in s.split(';'))),mean_arm_phyloP=part.arm_mean.mean(),mean_spacer_phyloP=part.spacer_mean.mean(),mean_delta=d.mean(),mean_delta_ci95_low=low,mean_delta_ci95_high=high,mean_delta_ci_method='10,000 whole-gene-block bootstrap resamples; percentile interval; equal-weight IR deltas',median_delta=float(np.median(d)),fraction_delta_positive=float(np.mean(d>0)),n_zero_delta=int((d==0).sum()),wilcoxon_two_sided_p=wp,sign_two_sided_p=stats.binomtest(int((d>0).sum()),len(nonzero),.5).pvalue if len(nonzero) and n>=10 else np.nan,rank_biserial=(ranks[nonzero>0].sum()-ranks[nonzero<0].sum())/ranktotal if ranktotal else np.nan,gene_balanced_mean_delta=gmeans.mean(),gene_balanced_median_delta=gmeans.median(),gene_balanced_wilcoxon_two_sided_p=gp)
    for key in ['wilcoxon_two_sided_p','sign_two_sided_p','gene_balanced_wilcoxon_two_sided_p']:
        value=row[key];row[key+'_underflow']=bool(value==0)
        row[key+'_report']='NA' if pd.isna(value) else '<1e-300' if value==0 else f'{value:.6g}'
    return row
def main():
    require_batch()
    df=pd.read_csv(OUT/'data/same_gene_loci.tsv.gz',sep='\t')
    scores=pd.concat([pd.read_csv(EXP/'scores'/f'{c}.tsv.gz',sep='\t') for c in df.chrom.unique()],ignore_index=True)
    assert scores.ir_id.is_unique and set(scores.ir_id)==set(df.ir_id)
    df=df.merge(scores,on='ir_id',validate='one_to_one')
    df['arm_scored_bases']=df.left_scored_bases+df.right_scored_bases
    df['arm_mean']=(df.left_phyloP_sum.fillna(0)+df.right_phyloP_sum.fillna(0))/df.arm_scored_bases.replace(0,np.nan)
    # A zero coverage arm contributes no score and no denominator; it remains
    # ineligible for all tests regardless of the other arm's coverage.
    df['spacer_mean']=df.spacer_phyloP_sum/df.spacer_scored_bases.replace(0,np.nan)
    df['delta_phyloP']=df.arm_mean-df.spacer_mean
    df['gene_block']=gene_blocks(df)
    for t in THRESHOLDS:df[f'passes_coverage_{int(t*100)}']=eligible(df,t)
    assert np.isfinite(df.loc[df.passes_coverage_50,['arm_mean','spacer_mean','delta_phyloP']]).all().all()
    df.to_csv(OUT/'data/locus_scores.tsv.gz',sep='\t',index=False,compression='gzip',na_rep='NA',float_format='%.15g')
    counts=json.loads((OUT/'metadata/context_summary.json').read_text());flow=[]
    for key,label in [('retained_calls','Retained hg38 IR calls'),('representative_irs','Representative hg38 IR loci'),('neither_arm_contained_in_gene','Neither arm fully contained in any gene'),('one_arm_contained_in_gene','Only one arm fully contained in any gene'),('both_arms_in_any_genes','Both arms fully contained in any genes'),('both_arms_different_genes_only','Both arms genic, no shared containing gene'),('same_gene_irs','Both arms in the same gene; spacer explicitly verified'),('same_intron_irs','Same annotated intron'),('strict_nonexonic_irs','Same gene, zero overlap with all-isoform exon union')]:
        flow.append(dict(step=key,label=label,coverage_threshold='NA',n_irs=counts[key]))
    rows=[];coverage=[]
    for cohort in COHORTS:
        mask=pd.Series(True,index=df.index) if cohort=='same_gene' else df[cohort]
        for t in THRESHOLDS:
            passed=eligible(df,t);part=df[mask&passed]
            flow.append(dict(step=cohort+'_coverage_pass',label=cohort.replace('_',' ')+'; each region passes',coverage_threshold=t,n_irs=len(part)))
            rows.append(paired_stats(part,cohort,t))
            for region in ['left','right','spacer']:
                coverage.append(dict(cohort=cohort,coverage_threshold=t,region=region,n_context_loci=int(mask.sum()),n_region_pass=int((mask&(df[region+'_coverage']>=t)).sum()),n_all_three_pass=len(part),n_region_zero_coverage=int((mask&(df[region+'_scored_bases']==0)).sum())))
    pd.DataFrame(flow).to_csv(OUT/'data/cohort_flow.tsv',sep='\t',index=False)
    pd.DataFrame(rows).to_csv(OUT/'data/paired_tests.tsv',sep='\t',index=False,na_rep='NA',float_format='%.15g')
    pd.DataFrame(coverage).to_csv(OUT/'data/coverage_filters.tsv',sep='\t',index=False)
    bychrom=[]
    for cohort in COHORTS:
        mask=pd.Series(True,index=df.index) if cohort=='same_gene' else df[cohort]
        for t in THRESHOLDS:
            for c,part in df[mask&eligible(df,t)].groupby('chrom'):
                bychrom.append(dict(cohort=cohort,coverage_threshold=t,chrom=c,n_irs=len(part),mean_delta=part.delta_phyloP.mean(),median_delta=part.delta_phyloP.median(),fraction_positive=(part.delta_phyloP>0).mean()))
    pd.DataFrame(bychrom).to_csv(OUT/'data/by_chromosome.tsv',sep='\t',index=False)
    pd.DataFrame(rows).to_string(index=False)
    print(pd.DataFrame(rows)[['cohort','coverage_threshold','n_irs','n_gene_blocks','mean_delta','median_delta','wilcoxon_two_sided_p','gene_balanced_wilcoxon_two_sided_p']].to_string(index=False),flush=True)
if __name__=='__main__':main()
