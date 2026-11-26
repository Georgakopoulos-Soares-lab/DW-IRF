"""Summarize bounded sequence evidence and paired chromosome sensitivities."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from common import EXP, OLD, LABELS, table
from audit_l1_sampling import concentration_radius

rng=np.random.default_rng(20261123)
def wilson(k,n):
    if not n:return np.nan,np.nan
    z=1.95996398454;p=k/n;den=1+z*z/n
    center=(p+z*z/(2*n))/den;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return center-half,center+half

alu=pd.read_csv(EXP/'results/alu_sequence_validation.tsv',sep='\t')
rows=[]
for keys,z in alu.groupby(['clade','identity_class']):
    k=int((z.sequence_substrate_class=='Alu-dominated').sum());lo,hi=wilson(k,len(z))
    rows.append(dict(clade=keys[0],identity_class=keys[1],eligible_pairs=int(z.sampling_stratum_N.iloc[0]),sampled=len(z),inverted_sequence_supported=int((z.alignment_status=='supported').sum()),alu_dominated=k,fraction_alu_dominated=k/len(z),wilson_ci_low=lo,wilson_ci_high=hi,mean_alignment_identity=z.alignment_identity.mean(),median_aligned_alu_fraction=z.joint_focal_fraction.median()))
table(pd.DataFrame(rows),'alu_sequence_validation_summary')

l1=pd.read_csv(EXP/'results/l1_full_arm_sequence_validation.tsv',sep='\t')
l1['age_group']=np.where(l1.subfamily.isin(LABELS[:6]),'Recent HS/PA2–6','Older PA7–16')
l1['design_weight']=l1.sampling_stratum_N/l1.groupby(['subfamily','overlap_proxy']).ir_id.transform('size')
proxy_path=EXP/'results/l1_pair_overlap_proxy_summary.tsv'
if proxy_path.exists():
    proxy_summary=pd.read_csv(proxy_path,sep='\t')
else:
    proxy_summary=pd.read_csv(EXP/'results/l1_paired_substrate_classes.tsv',sep='\t')
    proxy_summary=proxy_summary.drop(columns=['sequence_substrate_class'],errors='ignore')
    table(proxy_summary,'l1_pair_overlap_proxy_summary')
catalogue_classes=[]
for r in proxy_summary.itertuples():
    sample=l1[(l1.subfamily==r.subfamily)&(l1.overlap_proxy==r.overlap_proxy)]
    for klass,n in sample.sequence_substrate_class.value_counts().items():
        catalogue_classes.append(dict(subfamily=r.subfamily,overlap_proxy=r.overlap_proxy,sequence_substrate_class=klass,representative_loci=int(n),evidence_source='sampled_full_arm_alignment'))
    remaining=int(r.representative_loci)-len(sample)
    if remaining:
        catalogue_classes.append(dict(subfamily=r.subfamily,overlap_proxy=r.overlap_proxy,sequence_substrate_class='unresolved',representative_loci=remaining,evidence_source='unsampled'))
table(pd.DataFrame(catalogue_classes),'l1_paired_substrate_classes')
rows=[]
for age,z in l1.groupby('age_group'):
    frame=z.groupby(['subfamily','overlap_proxy']).agg(population_N=('sampling_stratum_N','first'),sample_n=('ir_id','size'))
    radius,_=concentration_radius(frame)
    ess=z.design_weight.sum()**2/np.square(z.design_weight).sum()
    for klass in ['L1-dominated','mixed','incidental','unresolved']:
        hit=z.sequence_substrate_class.eq(klass)
        n=int(hit.sum());lo,hi=wilson(n,len(z))
        # Resample complete chromosomes, retaining each sampled locus's fixed design weight.
        ch=z.assign(numerator=z.design_weight*hit).groupby('chrom')[['numerator','design_weight']].sum().reindex(sorted(l1.chrom.unique()),fill_value=0)
        weights=rng.multinomial(len(ch),np.full(len(ch),1/len(ch)),size=5000)
        boot=weights@ch.to_numpy();fraction=boot[:,0]/boot[:,1]
        ci=np.nanquantile(fraction,[.025,.975])
        if not n:
            ci=np.array([np.nan,np.nan])
        point=z.loc[hit,'design_weight'].sum()/z.design_weight.sum()
        rows.append(dict(
            age_group=age,sequence_substrate_class=klass,sampled=len(z),observed_count=n,
            unweighted_fraction=n/len(z),design_weighted_fraction=point,
            wilson_ci_low=np.nan,wilson_ci_high=np.nan,
            chromosome_ci_low=np.nan,chromosome_ci_high=np.nan,
            historical_raw_wilson_low=lo,historical_raw_wilson_high=hi,
            historical_geographic_low=ci[0],historical_geographic_high=ci[1],
            design_ci_low=max(0,point-radius),design_ci_high=min(1,point+radius),
            ci_method='conservative Hoeffding under nominal independent-stratum SRSWOR',
            kish_ESS=ess,population_N=int(frame.population_N.sum()),
            inference_target='pipeline outcome among focal-assigned catalogue representatives',
            unresolved_handling='retained as unresolved; zero in validated-positive numerator',
        ))
table(pd.DataFrame(rows),'l1_sequence_class_summary')

sensitivity=[]
for cutoff in [.25,.5,.75]:
    for age,z in l1.groupby('age_group'):
        selected=(z.alignment_status=='supported')&(z.any_L1_joint_focal_fraction>=cutoff)
        sensitivity.append(dict(analysis='L1_sequence_attribution',sensitivity=f'joint_any_L1_fraction_≥{cutoff:g}',age_group=age,n=len(z),supported=int(selected.sum()),fraction=float(selected.mean()),weighted_fraction=z.loc[selected,'design_weight'].sum()/z.design_weight.sum()))
for name,z in [('all',l1),('no_SD',l1[(l1.sd_left_bp==0)&(l1.sd_right_bp==0)]),('any_SD',l1[(l1.sd_left_bp>0)|(l1.sd_right_bp>0)])]:
    for age,g in z.groupby('age_group'):
        k=int((g.sequence_substrate_class=='L1-dominated').sum())
        sensitivity.append(dict(analysis='L1_sequence_context',sensitivity=name,age_group=age,n=len(g),supported=k,fraction=k/len(g)))
table(pd.DataFrame(sensitivity),'sequence_sensitivity_results')

# The external within-catalogue length effect uses paired chromosome resampling.
c=pd.read_csv(EXP/'results/alu_enrichment_by_chromosome.tsv',sep='\t')
f=c.query("catalogue=='external' and universe=='all_primary' and label=='Alu'")
a=f[f.cohort=='≥200'].sort_values('chrom')[['overlap_bp','alu_bp','arm_bp','genome_bp']].to_numpy(float)
b=f[f.cohort=='≥1000'].sort_values('chrom')[['overlap_bp','alu_bp','arm_bp','genome_bp']].to_numpy(float)
w=rng.multinomial(len(a),np.full(len(a),1/len(a)),size=5000)
def enrichment(v):return v[...,0]/v[...,1]/(v[...,2]/v[...,3])
ra,rb=enrichment(w@a),enrichment(w@b)
s=pd.DataFrame([dict(comparison='external_≥200_vs_≥1000',ratio=enrichment(a.sum(axis=0))/enrichment(b.sum(axis=0)),ratio_ci_low=np.quantile(ra/rb,.025),ratio_ci_high=np.quantile(ra/rb,.975),difference=enrichment(a.sum(axis=0))-enrichment(b.sum(axis=0)),difference_ci_low=np.quantile(ra-rb,.025),difference_ci_high=np.quantile(ra-rb,.975))])
table(s,'alu_within_catalogue_length_effect')
proxy=pd.read_csv(EXP/'results/l1_paired_majority_proxy_enrichment.tsv',sep='\t')
rho=spearmanr(proxy.age_rank,proxy.enrichment).statistic
trend_path=EXP/'results/l1_proxy_age_trend.tsv'
if not trend_path.exists() or 'chromosome_ci_low' not in pd.read_csv(trend_path,sep='\t').columns:
    table(pd.DataFrame([dict(analysis='pooled_coordinate_majority_opposite_copy_mask',n_subfamilies=len(proxy),spearman_age_vs_enrichment=rho,evidence='coordinate_proxy; no whole-catalogue alignment validation')]),'l1_proxy_age_trend')
parts=[]
for name in ['l1_sensitivity_results','sequence_sensitivity_results']:
    frame=pd.read_csv(EXP/f'results/{name}.tsv',sep='\t');frame['source_table']=name;parts.append(frame)
frame=pd.read_csv(EXP/'results/alu_length_identity_stratification.tsv',sep='\t');frame['source_table']='alu_length_identity_stratification';parts.append(frame)
table(pd.concat(parts,ignore_index=True,sort=False),'sensitivity_results')
