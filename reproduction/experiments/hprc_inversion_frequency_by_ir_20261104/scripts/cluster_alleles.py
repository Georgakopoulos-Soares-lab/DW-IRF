"""Deterministic, IR-blind bounded-diameter inversion geometry clustering.

Exact geometry nodes are visited in chromosome/left/right order. A node can
join a cluster only if BOTH endpoint diameters remain <= tolerance, all spans
remain within 10%, and the common interval covers >=90% of the longest span.
Among eligible clusters choose the nearest original seed (Chebyshev, then L1,
then seed coordinates). No single-linkage chaining is possible. An actual
member nearest the unweighted coordinate medians supplies representative cuts.
"""
import sys
sys.dont_write_bytecode=True
import hashlib,json
from collections import defaultdict
import numpy as np
import pandas as pd
from settings import *

CUTS=['chrom','breakpoint1_0based_cut','breakpoint2_0based_cut']
TOLERANCES={'exact':0,'tight_25bp':25,'primary_100bp':100,'loose_500bp':500}

def geometry_clusters(coords,tolerance):
    """Only chromosome-local integer coordinates enter this function."""
    clusters=[];active=[]
    for node_id,(left,right) in enumerate(coords):
        left,right=int(left),int(right);length=right-left
        active=[i for i in active if left-clusters[i]['min_left']<=tolerance]
        candidates=[]
        for i in active:
            c=clusters[i];rmin=min(c['min_right'],right);rmax=max(c['max_right'],right)
            lmax=max(c['max_left'],left);longest=max(c['max_length'],length);shortest=min(c['min_length'],length)
            if rmax-rmin<=tolerance and shortest>=.9*longest and rmin-lmax>=.9*longest:
                a,b=c['seed'];candidates.append((max(abs(left-a),abs(right-b)),abs(left-a)+abs(right-b),a,b,i))
        if not candidates:
            i=len(clusters);clusters.append(dict(seed=(left,right),min_left=left,max_left=left,min_right=right,max_right=right,min_length=length,max_length=length,nodes=[]));active.append(i)
        else:i=min(candidates)[-1]
        c=clusters[i];c['nodes'].append(node_id);c['max_left']=max(c['max_left'],left);c['min_right']=min(c['min_right'],right);c['max_right']=max(c['max_right'],right);c['min_length']=min(c['min_length'],length);c['max_length']=max(c['max_length'],length)
    return clusters

def make_alleles(events,run,tolerance):
    records=[];assignments=[]
    for chrom,part in events.groupby('chrom',sort=False):
        nodes=part.groupby(CUTS[1:],sort=True).groups;keys=list(nodes);coords=np.asarray(keys,dtype=np.int64)
        clusters=geometry_clusters(coords,tolerance)
        for k,c in enumerate(clusters,1):
            node_ids=c['nodes'];positions=coords[node_ids];med=np.median(positions,axis=0)
            rep=min(node_ids,key=lambda j:(float(np.max(np.abs(coords[j]-med))),float(np.sum(np.abs(coords[j]-med))),int(coords[j,0]),int(coords[j,1])))
            left,right=map(int,coords[rep]);indices=[idx for j in node_ids for idx in nodes[keys[j]]];members=events.loc[indices]
            categories=sorted(members.record_category.unique());paired=members.same_ir_paired_arm.astype(bool);anyarm=members.any_arm.astype(bool)
            category='same_ir_paired' if paired.any() else ('ir_not_paired' if anyarm.any() else 'no_ir')
            rep_members=events.loc[nodes[keys[rep]]];assert rep_members.record_category.nunique()==1
            rep_category=rep_members.record_category.iloc[0]
            subtype='not_applicable'
            if category=='ir_not_paired':subtype='both_breakpoints_in_arms_not_paired' if members.both_arm.any() else 'exactly_one_breakpoint_in_arm'
            allele_id=f'{run}_{chrom}_{k:05d}';ncarriers=members.sample_id.nunique();assert 1<=ncarriers<=N
            ir_ids=sorted(set(x for text in members.supporting_ir_ids.fillna('') for x in text.split(';') if x))
            signature=hashlib.sha256('\n'.join(sorted(members.event_id)).encode()).hexdigest()
            record=dict(allele_id=allele_id,clustering=run,breakpoint_tolerance_bp=tolerance,chrom=chrom,representative_left_cut=left,representative_right_cut=right,inversion_length_bp=right-left,n_individual_records=len(members),n_carriers=ncarriers,carrier_frequency=ncarriers/N,n_exact_breakpoint_pairs=len(node_ids),min_left_cut=c['min_left'],max_left_cut=c['max_left'],min_right_cut=c['min_right'],max_right_cut=c['max_right'],left_cut_range_bp=c['max_left']-c['min_left'],right_cut_range_bp=c['max_right']-c['min_right'],min_span_bp=c['min_length'],max_span_bp=c['max_length'],common_span_reciprocal_fraction=(c['min_right']-c['max_left'])/c['max_length'],ir_category=category,category_label=LABELS[category],category2_subtype=subtype,representative_ir_category=rep_category,ir_category_concordant=len(categories)==1,member_ir_categories=';'.join(categories),n_paired_records=int(paired.sum()),n_paired_carriers=members.loc[paired,'sample_id'].nunique(),n_any_arm_records=int(anyarm.sum()),n_both_arm_records=int(members.both_arm.sum()),n_supporting_ir_calls=len(ir_ids),supporting_ir_ids=';'.join(ir_ids),n_both_confident_carriers=members.loc[members.confidence_status=='both_confident','sample_id'].nunique(),n_confident_records=int((members.confidence_status=='both_confident').sum()),n_duplicate_carrier_records=len(members)-ncarriers,sample_ids=';'.join(sorted(members.sample_id.unique())),genotypes=';'.join(sorted(members.genotype.unique())),source_classes=';'.join(sorted(members.source_class.unique())),membership_sha256=signature)
            assert record['left_cut_range_bp']<=tolerance and record['right_cut_range_bp']<=tolerance
            assert record['common_span_reciprocal_fraction']>=.9 and record['min_span_bp']>=.9*record['max_span_bp']
            records.append(record)
            assignments.extend(dict(event_id=r.event_id,sample_id=r.sample_id,clustering=run,allele_id=allele_id,record_category=r.record_category) for r in members.itertuples())
    alleles=pd.DataFrame(records);assignment=pd.DataFrame(assignments)
    assert len(assignment)==len(events) and assignment.event_id.is_unique and alleles.n_individual_records.sum()==len(events)
    per=assignment.groupby('allele_id').sample_id.nunique();assert np.array_equal(alleles.set_index('allele_id').n_carriers.sort_index(),per.sort_index())
    return alleles,assignment

def main():
    d=pd.read_csv(BROAD/'results/inversions_with_ir_and_confidence.tsv',sep='\t')
    maps=pd.read_csv(BROAD/'results/inversion_ir_mapping_with_confidence.tsv',sep='\t')
    support=maps.assign(ir_id=maps.chrom+'|'+maps.ir_raw_call_id).groupby('event_id').ir_id.agg(lambda x:';'.join(sorted(set(x))))
    d['supporting_ir_ids']=d.event_id.map(support).fillna('')
    d['record_category']=np.where(d.same_ir_paired_arm==1,'same_ir_paired',np.where(d.any_arm==1,'ir_not_paired','no_ir'))
    # Sorting is geometric only, independent of IR category and carrier count.
    d['_chrom_order']=d.chrom.str[3:].astype(int);d=d.sort_values(['_chrom_order']+CUTS[1:]+['event_id']).reset_index(drop=True)
    all_alleles=[];all_assignments=[]
    for run,tolerance in TOLERANCES.items():
        alleles,assignment=make_alleles(d,run,tolerance);all_alleles.append(alleles);all_assignments.append(assignment)
        print(run,'alleles',len(alleles),'categories',alleles.ir_category.value_counts().to_dict(),'mixed',int((~alleles.ir_category_concordant).sum()),flush=True)
    a=pd.concat(all_alleles,ignore_index=True);m=pd.concat(all_assignments,ignore_index=True)
    primary=a[a.clustering=='primary_100bp'].copy()
    p=m[m.clustering=='primary_100bp'].set_index('event_id').allele_id
    stability=[]
    membership={run:{key:set(g.event_id) for key,g in part.groupby('allele_id')} for run,part in m.groupby('clustering')}
    for row in primary.itertuples():
        current=membership['primary_100bp'][row.allele_id];s=dict(allele_id=row.allele_id)
        for run in ['tight_25bp','loose_500bp','exact']:
            ids=set(m.loc[(m.clustering==run)&m.event_id.isin(current),'allele_id']);sets=[membership[run][key] for key in ids]
            s[run+'_overlapping_clusters']=len(ids);s[run+'_identical_record_membership']=any(current==v for v in sets)
            s[run+'_best_record_jaccard']=max(len(current&v)/len(current|v) for v in sets)
        stability.append(s)
    primary=primary.merge(pd.DataFrame(stability),on='allele_id',validate='one_to_one')
    a.to_csv(EXP/'results/inversion_alleles_all_clustering.tsv',sep='\t',index=False,na_rep='NA')
    primary.to_csv(EXP/'results/inversion_alleles.tsv',sep='\t',index=False,na_rep='NA')
    m.to_csv(EXP/'results/record_to_allele_assignments.tsv.gz',sep='\t',index=False,compression='gzip')
    d.to_csv(EXP/'results/input_record_annotations.tsv.gz',sep='\t',index=False,compression='gzip')
    # Recluster the old both-confident subset independently, without deleting
    # nonconfident carriers from the primary full-cohort allele counts.
    conf=d[d.confidence_status=='both_confident']
    ca,cm=make_alleles(conf,'both_confident_100bp',100)
    ca.to_csv(EXP/'results/both_confident_inversion_alleles.tsv',sep='\t',index=False,na_rep='NA')
    cm.to_csv(EXP/'results/both_confident_record_assignments.tsv.gz',sep='\t',index=False,compression='gzip')
    parameters=dict(primary_tolerance_bp=100,tighter_tolerance_bp=25,looser_tolerance_bp=500,span_ratio_min=.9,common_interval_min_fraction_of_longest_span=.9,clustering_rule=__doc__,primary_choice='Nearest compatible distinct-geometry distance median 16 bp, Q3 416 bp. 100 bp is a conservative intermediate threshold; 25/500 bp bracket common local jitter. This diagnostic is not a truth set and cannot validate allele identity.',IR_used_in_cluster_construction=False,category_rule='highest-precedence existing record support: paired if ANY member record has an actual opposite-arm same-IR mapping; otherwise associated if any member has any-arm overlap; otherwise none. Do not pair arms from different records. Boundary discordance is flagged and tested with representative-category and concordant-only sensitivities.',representative='actual member geometry nearest unweighted coordinate medians across distinct exact pairs; Chebyshev then L1 distance, then left/right tie break',carrier_rule='distinct sample_id within each allele / fixed 231; repeated records within a sample count once',exact_diagnostic='identical chromosome/left/right only',both_confident='independent clustering of 4738 both-confident records at 100 bp, denominator retained at 231; under-detection sensitivity, not callable allele frequency')
    (EXP/'metadata/clustering_parameters.json').write_text(json.dumps(parameters,indent=2)+'\n')

if __name__=='__main__':main()
