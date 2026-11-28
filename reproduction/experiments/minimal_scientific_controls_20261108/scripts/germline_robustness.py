"""Reuse strict PAV allele assignments; no reclassification or permutations."""
import sys
sys.dont_write_bytecode=True
import json
import numpy as np
import pandas as pd
from common import *

def main():
    setup()
    paths=[ROOT/'figures/data/hprc_inversions/data/inversions.tsv',
           ROOT/'figures/data/hprc_inversions/data/inversion_ir_mapping.tsv',
           ALLELES/'both_confident_inversion_alleles.tsv',
           ALLELES/'both_confident_record_assignments.tsv.gz']
    events=pd.read_csv(paths[0],sep='\t')
    maps=pd.read_csv(paths[1],sep='\t')
    alleles=pd.read_csv(paths[2],sep='\t')
    assigns=pd.read_csv(paths[3],sep='\t')
    assert len(events)==4738 and events.event_id.is_unique
    assert len(alleles)==886 and (alleles.ir_category=='same_ir_paired').sum()==428
    assert assigns.event_id.is_unique and set(assigns.event_id)==set(events.event_id)
    events=events.merge(assigns[['event_id','allele_id']],on='event_id',validate='one_to_one')
    events['paired']=events.event_id.isin(maps.event_id)
    assert int(events.paired.sum())==2571
    alleles['paired']=alleles.ir_category.eq('same_ir_paired')
    weights=chromosome_weights()
    rows=[]
    for unit,f in [('individual_record',events),('approximate_allele_any_member',alleles),
                   ('approximate_allele_representative',alleles.assign(paired=alleles.representative_ir_category.eq('same_ir_paired')))]:
        idx=chrom_index(f.chrom)
        den=np.bincount(idx,minlength=22)
        num=np.bincount(idx,weights=f.paired.astype(int),minlength=22)
        bs_den=weights@den
        draws=np.divide(weights@num,bs_den,out=np.full(len(weights),np.nan),where=bs_den>0)
        lo,hi=ci(draws)
        rows.append(dict(analysis='paired_proportion',unit=unit,n=len(f),paired_n=int(f.paired.sum()),
                         estimate=float(f.paired.mean()),ci95_low=lo,ci95_high=hi,
                         uncertainty='5000 whole-chromosome bootstrap; all within-chromosome loci/records remain together',
                         n_chromosomes=f.chrom.nunique(),n_individuals=events.sample_id.nunique()))
    # Freeze each record's minimum-d IR before imposing the edge exclusion.
    best=maps.sort_values(['event_id','d_homology','ir_raw_call_id']).drop_duplicates('event_id').copy()
    best=best.merge(events[['event_id','allele_id']],on='event_id',validate='one_to_one')
    distances=np.column_stack([best.left_breakpoint-best.left_start_0based,
                              best.left_end_0based-best.left_breakpoint,
                              best.right_breakpoint-best.right_start_0based,
                              best.right_end_0based-best.right_breakpoint])
    assert (distances>=0).all()
    best['minimum_arm_edge_distance_bp']=distances.min(axis=1)
    best['interior_gt10bp']=best.minimum_arm_edge_distance_bp>CONFIG['germline']['edge_exclusion_bp']
    for subset,f in [('all_paired',best),('both_cuts_gt10bp_from_arm_edges',best[best.interior_gt10bp])]:
        for unit,g in [('individual_record',f),('approximate_allele_equal_weight',f.groupby(['allele_id','chrom'],as_index=False).d_homology.median())]:
            lo,hi=median_chrom_ci(g)
            idx=chrom_index(g.chrom);den=np.bincount(idx,minlength=22)
            num=np.bincount(idx,weights=g.d_homology.le(.05).astype(int),minlength=22)
            bs_den=weights@den;draws=np.divide(weights@num,bs_den,out=np.full(len(weights),np.nan),where=bs_den>0)
            flo,fhi=ci(draws)
            rows.append(dict(analysis='median_normalized_offset',subset=subset,unit=unit,n=len(g),
                             estimate=float(g.d_homology.median()),ci95_low=lo,ci95_high=hi,
                             fraction_d_le_005=float(g.d_homology.le(.05).mean()),fraction_ci95_low=flo,fraction_ci95_high=fhi,
                             n_records=len(f),n_approximate_alleles=f.allele_id.nunique(),
                             n_individuals=f.sample_id.nunique(),n_frozen_winning_ir_calls=f[['chrom','ir_raw_call_id']].drop_duplicates().shape[0],
                             n_chromosomes=g.chrom.nunique(),uncertainty='5000 whole-chromosome bootstrap; descriptive conditional correspondence'))
    # Save compact record evidence without per-individual identifiers.
    keep=['event_id','allele_id','chrom','ir_raw_call_id','d_homology','minimum_arm_edge_distance_bp','interior_gt10bp']
    best[keep].to_csv(EXP/'results/germline_frozen_mapping_edge_audit.tsv',sep='\t',index=False)
    write_table('germline_locus_edge_robustness.tsv',rows)
    original_mean=events.groupby('sample_id').paired.mean().mean()
    metadata=dict(status='PASS',no_new_permutations=True,original_equal_individual_paired_fraction=float(original_mean),
                  observed_records=len(events),paired_records=int(events.paired.sum()),approximate_alleles=len(alleles),
                  paired_alleles=int(alleles.paired.sum()),edge_excluded_records=int((~best.interior_gt10bp).sum()),
                  confidence_intervals='22-autosome block bootstrap describes genomic heterogeneity in this fixed cohort, not mutation-origin uncertainty',
                  locus_pairing='existing any-member rule; representative-only sensitivity separately reported',
                  mapping_choice=CONFIG['germline']['mapping_choice'],
                  before_individual_mean_median_d=float(best.groupby('sample_id').d_homology.median().mean()))
    (EXP/'metadata/germline_validation.json').write_text(json.dumps(metadata,indent=2)+'\n')
    manifest('germline',paths)
    print(json.dumps(metadata,indent=2))
    print(pd.DataFrame(rows)[['analysis','unit','n','estimate','ci95_low','ci95_high']].to_string(index=False))

if __name__=='__main__':main()
