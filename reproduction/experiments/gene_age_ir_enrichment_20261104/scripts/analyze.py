"""Local gene-age overlaps, whole-mask circular null, and length-adjusted odds."""
import sys
sys.dont_write_bytecode=True
from settings import *
import json,hashlib,time
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

def merge(intervals):
    out=[]
    for a,b in sorted(map(tuple,intervals)):
        if out and a<=out[-1][1]:out[-1][1]=max(out[-1][1],int(b))
        else:out.append([int(a),int(b)])
    return np.asarray(out,dtype=np.int64).reshape(-1,2)

class Mask:
    def __init__(self,intervals,length):
        self.x=np.asarray(intervals,dtype=np.int64).reshape(-1,2);self.L=int(length)
        assert len(self.x) and ((self.x[:,0]>=0)&(self.x[:,1]<=length)&(self.x[:,1]>self.x[:,0])).all()
        assert (self.x[1:,0]>self.x[:-1,1]).all(),'Existing mask must already be merged'
        self.s=self.x[:,0];self.e=self.x[:,1];self.prefix=np.r_[0,np.cumsum(self.e-self.s)];self.bp=int(self.prefix[-1])
    def f0(self,x):
        x=np.asarray(x,dtype=np.int64);i=np.searchsorted(self.s,x,side='right')-1;j=np.maximum(i,0)
        return np.where(i<0,0,self.prefix[j]+np.clip(x-self.s[j],0,self.e[j]-self.s[j]))
    def periodic(self,x):
        q,r=np.divmod(np.asarray(x,dtype=np.int64),self.L)
        return q*self.bp+self.f0(r)
    def overlap(self,a,b,shift=0):return self.periodic(np.asarray(b)-shift)-self.periodic(np.asarray(a)-shift)

def intersect_bp(a,b):
    i=j=total=0
    while i<len(a) and j<len(b):
        lo=max(a[i,0],b[j,0]);hi=min(a[i,1],b[j,1]);total+=max(0,int(hi-lo))
        if a[i,1]<=b[j,1]:i+=1
        else:j+=1
    return total

def explicitly_shift(mask,offset):
    x=mask.x+offset;a=x[:,0]%mask.L;b=a+(mask.e-mask.s);wrap=b>mask.L
    shifted=merge(np.vstack([np.c_[a[~wrap],b[~wrap]],np.c_[a[wrap],np.full(wrap.sum(),mask.L)],np.c_[np.zeros(wrap.sum(),dtype=np.int64),b[wrap]-mask.L]]))
    assert int(np.diff(shifted,axis=1).sum())==mask.bp
    return shifted

def logistic(data,cohort,threshold,categorical=False):
    y=data[threshold].astype(int);age=data.ordered_age_index.astype(float);length=np.log10(data.gene_length_bp.astype(float))
    output=[];fits={}
    for adjusted in [False,True]:
        x=pd.DataFrame({'ordered_age_index':age})
        if adjusted:x['log10_gene_length_bp']=length
        x=sm.add_constant(x,has_constant='add');fit=sm.GLM(y,x,family=sm.families.Binomial()).fit(maxiter=100)
        assert fit.converged;fits[adjusted]=fit;ci=fit.conf_int()
        for term in x.columns:
            output.append(dict(cohort=cohort,threshold=threshold,model='age_length_adjusted' if adjusted else 'age_only',term=term,n_genes=len(data),positive_genes=int(y.sum()),coefficient=float(fit.params[term]),standard_error=float(fit.bse[term]),odds_ratio=float(np.exp(fit.params[term])),ci95_low=float(np.exp(ci.loc[term,0])),ci95_high=float(np.exp(ci.loc[term,1])),p_value=float(fit.pvalues[term]),log_likelihood=float(fit.llf),converged=fit.converged,age_step_unit='one broad age class toward younger (0 ancient to 5 primate)',CI_method='model-based binomial-logistic Wald 95%'))
    info=dict(cohort=cohort,threshold=threshold,n_genes=len(data),positive_genes=int(y.sum()))
    for adjusted,label in [(False,'unadjusted'),(True,'length_adjusted')]:
        row=next(r for r in output if r['model']==('age_length_adjusted' if adjusted else 'age_only') and r['term']=='ordered_age_index')
        for key in ['odds_ratio','ci95_low','ci95_high','p_value']:info[label+'_'+key]=row[key]
    if categorical:
        # One prespecified check of the equal age-step assumption, primary
        # protein-coding >=1-bp model only; no extra covariates added.
        x=pd.get_dummies(data.broad_age_class).reindex(columns=CLASSES,fill_value=False).iloc[:,1:].astype(float)
        x['log10_gene_length_bp']=length;x=sm.add_constant(x,has_constant='add')
        cf=sm.GLM(y,x,family=sm.families.Binomial()).fit(maxiter=100);assert cf.converged
        lr=max(0.,2*(cf.llf-fits[True].llf));df=int(cf.df_model-fits[True].df_model);p=float(stats.chi2.sf(lr,df))
        info.update(categorical_vs_ordered_LR=lr,categorical_vs_ordered_df=df,categorical_vs_ordered_p=p)
        ci=cf.conf_int()
        for term in x.columns:
            output.append(dict(cohort=cohort,threshold=threshold,model='categorical_age_length_adjusted',term=term,n_genes=len(data),positive_genes=int(y.sum()),coefficient=float(cf.params[term]),standard_error=float(cf.bse[term]),odds_ratio=float(np.exp(cf.params[term])),ci95_low=float(np.exp(ci.loc[term,0])),ci95_high=float(np.exp(ci.loc[term,1])),p_value=float(cf.pvalues[term]),log_likelihood=float(cf.llf),converged=cf.converged,age_step_unit='age-class contrasts relative to ancient; separate log10 length coefficient',CI_method='model-based binomial-logistic Wald 95%'))
    return output,info

def main():
    started=time.time();frozen=json.loads((EXP/'metadata/age_mapping_freeze.json').read_text())
    assert hashlib.sha256((EXP/'data/age_class_mapping.tsv').read_bytes()).hexdigest()==frozen['sha256']
    genes=pd.read_csv(EXP/'data/mapped_gene_age.tsv',sep='\t',dtype={'gene_id':str});genes.ordered_age_index=genes.ordered_age_index.astype(int)
    assert genes.annotation_gene_id.is_unique
    sizes={c:int(n) for c,n in (line.split() for line in SIZES.read_text().splitlines()) if c in CHROMS}
    bed=pd.read_csv(IR_BED,sep='\t',header=None,usecols=[0,1,2],names=['chrom','start','end'])
    masks={c:Mask(bed.loc[bed.chrom==c,['start','end']].to_numpy(),sizes[c]) for c in CHROMS}
    assert sum(m.bp for m in masks.values())==474577610,'Production genic IR-mask provenance mismatch'
    genes['IR_overlap_bp']=0;direct_genes=0
    for c,mask in masks.items():
        ix=genes.index[genes.chrom==c];part=genes.loc[ix];assert (part.end_0based<=mask.L).all()
        overlap=mask.overlap(part.start_0based,part.end_0based);genes.loc[ix,'IR_overlap_bp']=overlap
        # Independent direct array intersection for every mapped gene.
        for r,expected in zip(part.itertuples(),overlap):
            actual=int(np.maximum(0,np.minimum(mask.e,r.end_0based)-np.maximum(mask.s,r.start_0based)).sum())
            assert actual==expected;direct_genes+=1
    assert direct_genes==len(genes)
    genes['IR_overlap_fraction']=genes.IR_overlap_bp/genes.gene_length_bp
    genes['has_ir_overlap']=genes.IR_overlap_bp>=1
    genes['has_ir_overlap_100bp']=genes.IR_overlap_bp>=100
    genes['has_ir_overlap_1pct']=100*genes.IR_overlap_bp>=genes.gene_length_bp
    assert genes.IR_overlap_fraction.between(0,1).all()
    genes.to_csv(EXP/'results/gene_level_ir_overlap.tsv',sep='\t',index=False,na_rep='NA')
    cohorts={'protein_coding':genes[genes.is_protein_coding].copy(),'all_age_annotated':genes.copy()}
    union={};keys=[];rows=[];by_chrom={};expected=[]
    for cohort,data in cohorts.items():
        for index,age in enumerate(CLASSES):
            key=(cohort,age);keys.append(key);subset=data[data.broad_age_class==age];intervals={};observed=merged_bp=0;analytic=0.
            for c,mask in masks.items():
                x=merge(subset.loc[subset.chrom==c,['start_0based','end_0based']].to_numpy());intervals[c]=x
                bp=int(np.diff(x,axis=1).sum());ov=int(mask.overlap(x[:,0],x[:,1]).sum());merged_bp+=bp;observed+=ov;analytic+=bp*mask.bp/mask.L
                if len(x):by_chrom.setdefault(c,[]).append((len(keys)-1,x))
            union[key]=intervals;expected.append(analytic)
            rows.append(dict(cohort=cohort,broad_age_class=age,ordered_age_index=index,n_genes=len(subset),total_gene_body_bp=int(subset.gene_length_bp.sum()),merged_gene_body_bp=merged_bp,overlapping_gene_bp_removed=int(subset.gene_length_bp.sum())-merged_bp,observed_IR_overlap_bp=observed,summed_per_gene_IR_overlap_bp=int(subset.IR_overlap_bp.sum()),fraction_gene_bp_in_IR=observed/merged_bp if merged_bp else np.nan,genes_with_any_IR_overlap=int(subset.has_ir_overlap.sum()),fraction_genes_with_any_IR_overlap=float(subset.has_ir_overlap.mean()),analytic_expected_overlap_bp=analytic))
    work={}
    for c,parts in by_chrom.items():
        arrays=np.vstack([x for _,x in parts]);groups=np.concatenate([np.full(len(x),k,dtype=int) for k,x in parts]);work[c]=(arrays,groups)
    rng=np.random.default_rng(SEED);null=np.zeros((1000,len(keys)),dtype=np.int64);offsets=np.zeros((1000,len(CHROMS)),dtype=np.int64)
    audit_iterations={0,1,499,998,999};physical_checks=0
    for iteration in range(1000):
        for j,c in enumerate(CHROMS):
            mask=masks[c];offset=int(rng.integers(0,mask.L));offsets[iteration,j]=offset
            if c not in work:continue
            arrays,groups=work[c];counts=mask.overlap(arrays[:,0],arrays[:,1],shift=offset)
            null[iteration]+=np.bincount(groups,weights=counts,minlength=len(keys)).astype(np.int64)
            if iteration in audit_iterations:
                shifted=explicitly_shift(mask,offset)
                for k,x in by_chrom[c]:
                    assert intersect_bp(x,shifted)==int(counts[groups==k].sum());physical_checks+=1
        if (iteration+1)%200==0:print('Completed whole-mask shift',iteration+1,'/ 1000',flush=True)
    result=pd.DataFrame(rows)
    for k,row in result.iterrows():
        values=null[:,k];observed=int(row.observed_IR_overlap_bp);mu=float(values.mean());q=np.quantile(values,[.025,.975]);mcse=float(values.std(ddof=1)/np.sqrt(1000));t=stats.t.ppf(.975,999)
        upper=(1+int((values>=observed).sum()))/1001;lower=(1+int((values<=observed).sum()))/1001
        entries=dict(null_mean_bp=mu,null_median_bp=float(np.median(values)),null_q025_bp=q[0],null_q975_bp=q[1],null_mean_mc_ci95_low_bp=max(0,mu-t*mcse),null_mean_mc_ci95_high_bp=mu+t*mcse,observed_expected_ratio=observed/mu if mu else np.nan,empirical_p_upper=upper,empirical_p_lower=lower,empirical_p_two_sided=min(1,2*min(upper,lower)),null_relative_q025=q[0]/mu if mu else np.nan,null_relative_q975=q[1]/mu if mu else np.nan,ratio_null_denominator_interval_low=observed/q[1] if q[1]>0 else np.nan,ratio_null_denominator_interval_high=observed/q[0] if q[0]>0 else np.nan,null_mean_analytic_error_in_MC_SE=(mu-row.analytic_expected_overlap_bp)/mcse if mcse else np.nan,null_iterations=1000)
        for name,value in entries.items():result.loc[k,name]=value
    for cohort in cohorts:
        ix=result.index[result.cohort==cohort];result.loc[ix,'p_BH_six_age_classes']=multipletests(result.loc[ix,'empirical_p_two_sided'],method='fdr_bh')[1]
    result.to_csv(EXP/'results/gene_age_ir_enrichment.tsv',sep='\t',index=False,na_rep='NA')
    np.savez_compressed(EXP/'data/circular_shift_null.npz',overlap_bp=null,offsets=offsets,cohort=np.array([x[0]for x in keys]),age_class=np.array([x[1]for x in keys]),chromosomes=np.array(CHROMS))
    trend=[]
    for cohort,data in cohorts.items():
        ix=np.flatnonzero(result.cohort.to_numpy()==cohort);ratios=result.loc[ix,'observed_expected_ratio'].to_numpy();a=np.arange(6,dtype=float);centered=a-a.mean();ranks=stats.rankdata(null[:,ix]/result.loc[ix,'null_mean_bp'].to_numpy()[None,:],axis=1);ranks-=ranks.mean(axis=1)[:,None]
        null_rho=(ranks@centered)/np.sqrt(np.square(ranks).sum(axis=1)*np.square(centered).sum());rho=float(stats.spearmanr(a,ratios).statistic)
        up=(1+int((null_rho>=rho-1e-12).sum()))/1001;lo=(1+int((null_rho<=rho+1e-12).sum()))/1001
        trend.append(dict(cohort=cohort,statistic='Spearman broad-age index versus age-class observed/null-mean bp overlap',n_age_classes=6,rho=rho,empirical_p_upper=up,empirical_p_two_sided=min(1,2*min(up,lo)),null_iterations=1000,original_Claude_test_recovered=False))
    pd.DataFrame(trend).to_csv(EXP/'results/overall_age_trend.tsv',sep='\t',index=False)
    regressions=[];sens=[];lengths=[];binary=[];length_tests=[]
    for cohort,data in cohorts.items():
        for threshold in ['has_ir_overlap','has_ir_overlap_100bp','has_ir_overlap_1pct']:
            r,summary=logistic(data,cohort,threshold,categorical=cohort=='protein_coding' and threshold=='has_ir_overlap');regressions+=r;sens.append(summary)
            for age in CLASSES:
                x=data[data.broad_age_class==age];binary.append(dict(cohort=cohort,broad_age_class=age,threshold=threshold,n_genes=len(x),positive_genes=int(x[threshold].sum()),fraction_with_IR_overlap=float(x[threshold].mean())))
        for age in CLASSES:
            x=data[data.broad_age_class==age].gene_length_bp;q=x.quantile([.05,.25,.5,.75,.95]);lengths.append(dict(cohort=cohort,broad_age_class=age,n_genes=len(x),median_bp=q.loc[.5],q25_bp=q.loc[.25],q75_bp=q.loc[.75],q05_bp=q.loc[.05],q95_bp=q.loc[.95],mean_bp=float(x.mean()),minimum_bp=int(x.min()),maximum_bp=int(x.max())))
        kw=stats.kruskal(*(data.loc[data.broad_age_class==c,'gene_length_bp']for c in CLASSES));spearman=stats.spearmanr(data.ordered_age_index,np.log10(data.gene_length_bp))
        length_tests.extend([dict(cohort=cohort,test='Kruskal-Wallis gene-body length by broad age',statistic=kw.statistic,p_value=kw.pvalue,n_genes=len(data)),dict(cohort=cohort,test='Spearman age index versus log10 gene-body length',statistic=spearman.statistic,p_value=spearman.pvalue,n_genes=len(data))])
    pd.DataFrame(regressions).to_csv(EXP/'results/gene_age_regression.tsv',sep='\t',index=False)
    pd.DataFrame(sens).to_csv(EXP/'results/sensitivity_summary.tsv',sep='\t',index=False,na_rep='NA')
    pd.DataFrame(binary).to_csv(EXP/'results/gene_age_binary_sensitivity.tsv',sep='\t',index=False)
    pd.DataFrame(lengths).to_csv(EXP/'results/gene_length_by_age.tsv',sep='\t',index=False)
    pd.DataFrame(length_tests).to_csv(EXP/'results/gene_length_confounding_tests.tsv',sep='\t',index=False)
    (EXP/'metadata/analysis_validation.json').write_text(json.dumps(dict(validation_status='PASS',age_mapping_sha256_unchanged=True,all_mapped_genes_checked_against_direct_mask_intersections=direct_genes,positive_width_BED_base_intersections=True,existing_IR_mask_intervals=len(bed),existing_IR_mask_bp=sum(m.bp for m in masks.values()),IR_catalogue_rebuilt=False,iterations=1000,whole_mask_shift_coverage_preserved=True,independent_explicit_shift_intersection_checks=physical_checks,expected_analytic_overlap='sum over chromosomes: merged class gene bp * chromosome IR-arm bp / chromosome length',null_intervals='full 2.5th–97.5th shifted overlap; separate Monte Carlo CI of null mean saved',ratio_uncertainty='observed/null quantiles inverted; a null-denominator propagation interval, not a sampling confidence interval for fixed observed overlap',regression_CI='binomial GLM model-based Wald 95%; genes not guaranteed independent',elapsed_seconds=time.time()-started),indent=2)+'\n')
    print(result[result.cohort=='protein_coding'][['broad_age_class','n_genes','observed_expected_ratio','empirical_p_two_sided','p_BH_six_age_classes','fraction_genes_with_any_IR_overlap']].to_string(index=False),flush=True)
    print(pd.DataFrame(sens).to_string(index=False),flush=True)
if __name__=='__main__':main()
