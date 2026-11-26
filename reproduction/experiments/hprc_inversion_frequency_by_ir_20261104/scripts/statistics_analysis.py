"""Allele-level ranks/effects and a robust bounded-count size sensitivity model."""
import sys
sys.dont_write_bytecode=True
from settings import *
import json,itertools,warnings,importlib.metadata
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import expit
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

def summarize(data,label,category_col='ir_category'):
    rows=[]
    for category in CATEGORIES:
        part=data[data[category_col]==category];count=part.n_carriers.to_numpy();freq=count/N
        assert len(count)>0
        q=np.quantile(freq,[.25,.75]);cq=np.quantile(count,[.25,.75])
        row=dict(analysis=label,ir_category=category,category_label=LABELS[category],n_inversion_alleles=len(part),n_individual_records=int(part.n_individual_records.sum()),median_carrier_count=float(np.median(count)),mean_carrier_count=float(count.mean()),carrier_count_q25=cq[0],carrier_count_q75=cq[1],median_carrier_frequency=float(np.median(freq)),mean_carrier_frequency=float(freq.mean()),frequency_q25=q[0],frequency_q75=q[1],frequency_iqr=q[1]-q[0],max_carriers=int(count.max()),max_carrier_frequency=float(freq.max()),fraction_singleton=float((count==1).mean()),median_inversion_length_bp=float(part.inversion_length_bp.median()),fraction_category_discordant=float((~part.ir_category_concordant).mean()))
        for k in [2,5,10,20]:row[f'fraction_ge_{k}_carriers']=float((count>=k).mean())
        rows.append(row)
    return rows

def rank_tests(data,label,category_col='ir_category'):
    samples=[data.loc[data[category_col]==c,'n_carriers'].to_numpy() for c in CATEGORIES]
    h,p=stats.kruskal(*samples);n=sum(map(len,samples));rows=[dict(analysis=label,test='Kruskal-Wallis',group_a='all_three',group_b='all_three',n_a=n,n_b=np.nan,statistic=float(h),p_value=float(p),p_holm=np.nan,effect_type='eta_squared_H',effect_size=max(0.,float((h-2)/(n-3))),median_frequency_difference=np.nan,mean_frequency_difference=np.nan,mean_carrier_ratio=np.nan)]
    pairs=[]
    for i,j in itertools.combinations(range(3),2):
        a,b=samples[i],samples[j];u,p=stats.mannwhitneyu(a,b,alternative='two-sided',method='asymptotic',use_continuity=True)
        # Positive Cliff's delta means the second (stronger-association) group
        # tends to have more carriers; ties contribute zero.
        delta=1-2*float(u)/(len(a)*len(b))
        pairs.append(dict(analysis=label,test='Mann-Whitney U (two-sided, tie-corrected)',group_a=CATEGORIES[i],group_b=CATEGORIES[j],n_a=len(a),n_b=len(b),statistic=float(u),p_value=float(p),effect_type='Cliffs_delta_B_minus_A',effect_size=delta,median_frequency_difference=float(np.median(b)-np.median(a))/N,mean_frequency_difference=float(b.mean()-a.mean())/N,mean_carrier_ratio=float(b.mean()/a.mean())))
    corrected=multipletests([r['p_value'] for r in pairs],method='holm')[1]
    for r,q in zip(pairs,corrected):r['p_holm']=float(q)
    return rows+pairs

def size_model(data,label,category_col='ir_category'):
    """Logit mean model for observed allele carrier fraction; allele HC0 SEs.

    This is a quasi-mean sensitivity, not a claim of independent Bernoulli
    trials in 231 people. Responses are [n_carriers, 231-n_carriers]. Robust
    sandwich covariance is calculated with one independent score per allele.
    """
    x=pd.DataFrame(dict(intercept=np.ones(len(data)),ir_not_paired=(data[category_col]=='ir_not_paired').to_numpy(dtype=float),same_ir_paired=(data[category_col]=='same_ir_paired').to_numpy(dtype=float),log10_length=np.log10(data.inversion_length_bp.to_numpy(dtype=float))))
    y=np.c_[data.n_carriers.to_numpy(),N-data.n_carriers.to_numpy()]
    with warnings.catch_warnings(record=True) as ws:
        result=sm.GLM(y,x,family=sm.families.Binomial()).fit(cov_type='HC0',maxiter=200,tol=1e-10)
    assert result.converged and np.isfinite(result.params).all() and np.isfinite(result.cov_params()).all().all()
    # Independently reconstruct the per-allele sandwich covariance to ensure
    # the 231 denominator has NOT been mistaken for 231 independent rows.
    mu=np.asarray(result.predict(x));score=x.to_numpy()*(y[:,0]-N*mu)[:,None]
    bread=np.linalg.inv(x.to_numpy().T@((N*mu*(1-mu))[:,None]*x.to_numpy()))
    manual=bread@(score.T@score)@bread
    assert np.allclose(manual,result.cov_params(),atol=1e-9,rtol=1e-6)
    vectors={'ir_not_paired_vs_no_ir':np.array([0,1,0,0]),'same_ir_paired_vs_no_ir':np.array([0,0,1,0]),'same_ir_paired_vs_ir_not_paired':np.array([0,-1,1,0]),'per_10fold_inversion_length':np.array([0,0,0,1])}
    rows=[]
    for contrast,c in vectors.items():
        beta=float(c@result.params);se=float(np.sqrt(c@result.cov_params()@c));z=beta/se;p=2*stats.norm.sf(abs(z))
        rows.append(dict(analysis=label,model='bounded binomial-logit quasi-mean; per-allele HC0 sandwich',contrast=contrast,n_alleles=len(data),log_odds_coefficient=beta,robust_se=se,odds_ratio=float(np.exp(beta)),ci95_low=float(np.exp(beta-1.959963984540054*se)),ci95_high=float(np.exp(beta+1.959963984540054*se)),z_value=z,p_value=float(p),p_holm=np.nan,pearson_dispersion=float(result.pearson_chi2/result.df_resid),converged=bool(result.converged),sandwich_verified=True))
    for row,q in zip(rows[:3],multipletests([r['p_value'] for r in rows[:3]],method='holm')[1]):row['p_holm']=float(q)
    restriction=np.array([[0,1,0,0],[0,0,1,0]])
    wald=result.wald_test(restriction,scalar=True)
    joint=dict(analysis=label,test='IR category joint robust Wald, length-adjusted',group_a='all_three',group_b='all_three',n_a=len(data),n_b=np.nan,statistic=float(wald.statistic),p_value=float(wald.pvalue),p_holm=np.nan,effect_type='see robust size model odds ratios',effect_size=np.nan)
    # Standardize each category to the same pooled length distribution. These
    # are model predictions for observed alleles, not population frequencies.
    predictions=[];cov=np.asarray(result.cov_params());beta=np.asarray(result.params)
    for i,c in enumerate(CATEGORIES):
        design=x.copy();design.ir_not_paired=float(i==1);design.same_ir_paired=float(i==2)
        a=design.to_numpy();prob=expit(a@beta);mean=float(prob.mean());gradient=(a*(prob*(1-prob))[:,None]).mean(axis=0);se=float(np.sqrt(gradient@cov@gradient))
        predictions.append(dict(analysis=label,ir_category=c,standardized_mean_carrier_frequency=mean,ci95_low=max(0.,mean-1.959963984540054*se),ci95_high=min(1.,mean+1.959963984540054*se),standardization='pooled observed-allele length distribution'))
    details=dict(analysis=label,parameters=result.params.to_dict(),covariance=result.cov_params().to_dict(),pearson_dispersion=float(result.pearson_chi2/result.df_resid),log10_length_range=[float(x.log10_length.min()),float(x.log10_length.max())],warnings=[str(w.message) for w in ws])
    return rows,joint,predictions,details

def main():
    all_a=pd.read_csv(EXP/'results/inversion_alleles_all_clustering.tsv',sep='\t');conf=pd.read_csv(EXP/'results/both_confident_inversion_alleles.tsv',sep='\t');primary=all_a[all_a.clustering=='primary_100bp'].copy()
    datasets=[(label,g,'ir_category') for label,g in all_a.groupby('clustering',sort=False)]
    datasets.extend([('primary_representative_category',primary,'representative_ir_category'),('primary_concordant_only',primary[primary.ir_category_concordant],'ir_category'),('both_confident_100bp',conf,'ir_category')])
    summary=[];tests=[];models=[];preds=[];details=[];sensitivity=[]
    for label,data,col in datasets:
        s=summarize(data,label,col);r=rank_tests(data,label,col);m,j,p,detail=size_model(data,label,col)
        summary+=s;tests+=r+[j];models+=m;preds+=p;details.append(detail)
        means={row['ir_category']:row['mean_carrier_count'] for row in s};single={row['ir_category']:row['fraction_singleton'] for row in s}
        order=' < '.join(sorted(CATEGORIES,key=lambda k:means[k]));kw=r[0]
        base=dict(analysis=label,n_input_records=int(data.n_individual_records.sum()),n_alleles=len(data),category_assignment=col,mean_carrier_order_ascending=order,means_increase_no_ir_to_associated_to_paired=means['no_ir']<means['ir_not_paired']<means['same_ir_paired'],paired_mean_exceeds_associated=means['same_ir_paired']>means['ir_not_paired'],overall_kruskal_p=kw['p_value'],kruskal_eta_squared_H=kw['effect_size'],n_discordant_clusters=int((~data.ir_category_concordant).sum()),n_repeated_within_person_records=int(data.n_duplicate_carrier_records.sum()))
        for c in CATEGORIES:
            row=next(z for z in s if z['ir_category']==c);base[c+'_n_alleles']=row['n_inversion_alleles'];base[c+'_mean_carriers']=means[c];base[c+'_singleton_fraction']=single[c]
        for model in m:
            base[model['contrast']+'_adjusted_OR']=model['odds_ratio'];base[model['contrast']+'_adjusted_p_holm']=model['p_holm']
        sensitivity.append(base)
        print(label,'means',means,'KW p',kw['p_value'],'adjusted ORs',[(z['contrast'],round(z['odds_ratio'],3),z['p_holm']) for z in m[:3]],flush=True)
    s=pd.DataFrame(summary);s[s.analysis=='primary_100bp'].to_csv(EXP/'results/category_summary.tsv',sep='\t',index=False)
    s.to_csv(EXP/'results/category_summary_all_sensitivities.tsv',sep='\t',index=False)
    pd.DataFrame(tests).to_csv(EXP/'results/statistical_tests.tsv',sep='\t',index=False,na_rep='NA')
    pd.DataFrame(models).to_csv(EXP/'results/size_adjusted_models.tsv',sep='\t',index=False,na_rep='NA')
    pd.DataFrame(preds).to_csv(EXP/'results/size_standardized_predictions.tsv',sep='\t',index=False)
    pd.DataFrame(sensitivity).to_csv(EXP/'results/clustering_sensitivity.tsv',sep='\t',index=False,na_rep='NA')
    (EXP/'metadata/model_fits.json').write_text(json.dumps(details,indent=2)+'\n')
    aux=[]
    for subtype,g in primary[primary.ir_category=='ir_not_paired'].groupby('category2_subtype'):
        aux.append(dict(category2_subtype=subtype,n_inversion_alleles=len(g),n_individual_records=int(g.n_individual_records.sum()),median_carriers=float(g.n_carriers.median()),mean_carriers=float(g.n_carriers.mean()),fraction_singleton=float((g.n_carriers==1).mean()),mean_carrier_frequency=float(g.carrier_frequency.mean())))
    pd.DataFrame(aux).to_csv(EXP/'results/category2_auxiliary_summary.tsv',sep='\t',index=False)
    bins=[50,1000,10000,100000,1000000,np.inf];labels=['50-999 bp','1-9.99 kb','10-99.99 kb','100-999.99 kb','>=1 Mb']
    sized=primary.assign(length_bin=pd.cut(primary.inversion_length_bp,bins=bins,labels=labels,right=False))
    grouped=sized.groupby(['length_bin','ir_category'],observed=True).agg(n_alleles=('n_carriers','size'),median_carriers=('n_carriers','median'),mean_carriers=('n_carriers','mean'),mean_carrier_frequency=('carrier_frequency','mean')).reset_index()
    grouped.to_csv(EXP/'results/size_stratified_frequency.tsv',sep='\t',index=False)
    metadata=dict(software={k:importlib.metadata.version(k) for k in ['numpy','pandas','scipy','statsmodels','matplotlib']},tests='Kruskal-Wallis tie-corrected across 3 allele groups; two-sided tie-corrected asymptotic Mann-Whitney U with continuity correction; Holm adjustment within the 3 comparisons per analysis',effect_sizes='Kruskal rank eta-squared H = max(0, (H-k+1)/(n-k)); Cliff delta (positive means group B has larger carrier counts); median/mean frequency differences; mean count ratio B/A; adjusted carrier-odds ratios and 95% sandwich CIs',size_model='logit E[n_carriers/231 | observed allele, category, log10 length] = intercept + category indicators + beta*log10(length). Working binomial success/failure counts, per-allele HC0 sandwich (independently verified); not 231 independent statistical observations per allele.',size_model_limits='Observed alleles only; zero-carrier alleles absent; log10 size effect is linear. Approximate alleles and shared cohort/population structure can induce residual dependence. Not a mutation-rate or allele-age model.',multiple_testing='Holm within each set of 3 pairwise comparisons or 3 category contrasts; exploratory sensitivity runs are correlated and not independently confirmatory',sources=['https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.kruskal.html','https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.mannwhitneyu.html','https://www.statsmodels.org/stable/generated/statsmodels.genmod.generalized_linear_model.GLM.html','https://easystats.github.io/effectsize/reference/rank_epsilon_squared.html'])
    (EXP/'metadata/statistical_methods.json').write_text(json.dumps(metadata,indent=2)+'\n')

if __name__=='__main__':main()
