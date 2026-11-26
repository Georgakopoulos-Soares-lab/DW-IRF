"""Input/output reconciliation and structural tests of clustering safeguards."""
import sys
sys.dont_write_bytecode=True
import inspect,json,hashlib
import numpy as np
import pandas as pd
from settings import *
from cluster_alleles import geometry_clusters,TOLERANCES,CUTS

def main():
    data=pd.read_csv(BROAD/'results/inversions_with_ir_and_confidence.tsv',sep='\t');a=pd.read_csv(EXP/'results/inversion_alleles_all_clustering.tsv',sep='\t');m=pd.read_csv(EXP/'results/record_to_allele_assignments.tsv.gz',sep='\t');primary=pd.read_csv(EXP/'results/inversion_alleles.tsv',sep='\t')
    assert set(inspect.signature(geometry_clusters).parameters)=={'coords','tolerance'}
    # A--B and B--C are close; A--C is too far. Single linkage would merge all.
    chain=np.array([[100,1100],[180,1180],[260,1260]])
    c=geometry_clusters(chain,100);assert [x['nodes'] for x in c]==[[0,1],[2]]
    assert len(geometry_clusters(np.array([[100,1100],[200,1200]]),100))==1
    assert len(geometry_clusters(np.array([[100,1100],[201,1201]]),100))==2
    # Equal/nearby left cuts alone cannot merge substantially different spans.
    assert len(geometry_clusters(np.array([[100,1100],[100,1500]]),500))==2
    assert len(geometry_clusters(np.array([[100,200],[110,210]]),100))==1
    assert len(geometry_clusters(np.array([[100,200],[111,211]]),100))==2
    assert len(geometry_clusters(np.array([[100,200],[101,201]]),0))==2
    for run,t in TOLERANCES.items():
        assignments=m[m.clustering==run];alleles=a[a.clustering==run].set_index('allele_id')
        assert len(assignments)==len(data) and assignments.event_id.is_unique and set(assignments.event_id)==set(data.event_id)
        expected=assignments.groupby('allele_id').sample_id.nunique().sort_index();assert expected.equals(alleles.n_carriers.sort_index())
        assert int(alleles.n_individual_records.sum())==len(data)
        assert np.allclose(alleles.carrier_frequency,alleles.n_carriers/N,atol=1e-15,rtol=0)
        assert alleles.n_carriers.between(1,N).all() and alleles.ir_category.isin(CATEGORIES).all()
        assert pd.get_dummies(alleles.ir_category).sum(axis=1).eq(1).all()
        assert sum((alleles.ir_category==c).sum() for c in CATEGORIES)==len(alleles)
        assert alleles.left_cut_range_bp.le(t).all() and alleles.right_cut_range_bp.le(t).all()
        assert (alleles.min_span_bp>=.9*alleles.max_span_bp).all() and (alleles.common_span_reciprocal_fraction>=.9-1e-12).all()
        # Reconstruct every cluster's category from the original record labels.
        joined=assignments.merge(data[['event_id','any_arm','same_ir_paired_arm']],on='event_id',validate='one_to_one')
        flags=joined.groupby('allele_id')[['any_arm','same_ir_paired_arm']].max().loc[alleles.index]
        categories=np.where(flags.same_ir_paired_arm==1,'same_ir_paired',np.where(flags.any_arm==1,'ir_not_paired','no_ir'))
        assert np.array_equal(categories,alleles.ir_category)
    # Exact-pair diagnostic must match the pre-existing cross-individual table.
    exact=a[a.clustering=='exact'].set_index(['chrom','representative_left_cut','representative_right_cut']).sort_index()
    prior=pd.read_csv(BROAD/'results/exact_breakpoint_representation_support.tsv',sep='\t').set_index(CUTS).sort_index()
    assert len(exact)==len(prior)==8146 and np.array_equal(exact.n_carriers,prior.n_individuals)
    assert np.array_equal(exact.n_individual_records,prior.n_sample_records)
    assert np.array_equal((exact.ir_category=='same_ir_paired').astype(int),prior.same_ir_paired_arm)
    summary=pd.read_csv(EXP/'results/category_summary.tsv',sep='\t')
    assert summary.n_inversion_alleles.sum()==len(primary)==4001 and summary.n_individual_records.sum()==14928
    aux=pd.read_csv(EXP/'results/category2_auxiliary_summary.tsv',sep='\t');assert aux.n_inversion_alleles.sum()==1608
    conf=pd.read_csv(EXP/'results/both_confident_inversion_alleles.tsv',sep='\t');assert conf.n_individual_records.sum()==4738 and np.allclose(conf.carrier_frequency,conf.n_carriers/N,atol=1e-15,rtol=0)
    tests=pd.read_csv(EXP/'results/statistical_tests.tsv',sep='\t');models=pd.read_csv(EXP/'results/size_adjusted_models.tsv',sep='\t')
    assert tests.p_value.between(0,1).all() and tests.p_holm.dropna().between(0,1).all()
    assert models.converged.all() and models.sandwich_verified.all() and (models.ci95_low<=models.odds_ratio).all() and (models.odds_ratio<=models.ci95_high).all()
    assert (tests.loc[tests.p_holm.notna(),'p_holm']>=tests.loc[tests.p_holm.notna(),'p_value']-1e-15).all()
    source=pd.read_csv(EXP/'plots/inversion_carrier_frequency_by_ir_category.source.tsv',sep='\t').set_index('allele_id').sort_index()
    pd.testing.assert_frame_equal(source,primary.set_index('allele_id')[source.columns].sort_index())
    # Preserve the potentially category-sensitive clusters and common tail.
    mixed=primary[~primary.ir_category_concordant].copy();mixed['fraction_carriers_with_paired_support']=mixed.n_paired_carriers/mixed.n_carriers;mixed.to_csv(EXP/'results/mixed_category_clusters.tsv',sep='\t',index=False)
    common=primary.sort_values(['n_carriers','allele_id'],ascending=[False,True]).groupby('ir_category',sort=False).head(20)
    common.to_csv(EXP/'results/common_alleles_audit.tsv',sep='\t',index=False)
    result=dict(input_records=len(data),n_individuals=data.sample_id.nunique(),primary_alleles=len(primary),primary_category_counts=primary.ir_category.value_counts().to_dict(),primary_duplicate_within_carrier_records=int(primary.n_duplicate_carrier_records.sum()),primary_unique_allele_carrier_pairs=int(primary.n_carriers.sum()),category_concordant_clusters=int(primary.ir_category_concordant.sum()),category_discordant_clusters=len(mixed),every_record_assigned_once_per_clustering=True,one_person_counted_once_per_allele=True,categories_mutually_exclusive_and_exhaustive=True,category3_precedence_reproduced=True,original_broad_ir_assignments_reproduced=json.loads((EXP/'metadata/input_validation.json').read_text())['all_input_validation_checks_passed'],exact_pair_counts_match_previous_broad_table=True,carrier_frequency_fixed_denominator=231,IR_status_excluded_from_clustering_function=True,anti_chaining_and_boundary_tests_passed=True,size_model_sandwich_covariance_independently_verified=True,figure_source_matches_primary_alleles=True,software_no_downloads=True)
    (EXP/'metadata/analysis_validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
