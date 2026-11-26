"""Read-only verification of completed event/IR assignments and coordinate jitter."""
import sys
sys.dont_write_bytecode=True
import bisect,json,hashlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from settings import *

def main():
    path=BROAD/'results/inversions_with_ir_and_confidence.tsv';d=pd.read_csv(path,sep='\t')
    raw=pd.read_csv(BROAD/'compact/cohort_inversions.pass.tsv',sep='\t')
    maps=pd.read_csv(BROAD/'results/inversion_ir_mapping_with_confidence.tsv',sep='\t')
    samples=pd.read_csv(BROAD/'metadata/samples_used.tsv',sep='\t')
    assert len(samples)==N and samples.sample_id.nunique()==N and set(samples.sample_id)==set(d.sample_id)
    assert len(d)==14928 and d.event_id.is_unique and (d['filter']=='PASS').all()
    assert set(d.chrom)=={'chr'+str(i) for i in range(1,23)}
    assert (d.span_bp>=50).all() and (d.breakpoint2_0based_cut-d.breakpoint1_0based_cut==d.span_bp).all()
    pd.testing.assert_frame_equal(raw.set_index('event_id').sort_index(),d[raw.columns].set_index('event_id').sort_index())
    # Independently re-test the existing arm union with its CLOSED breakpoint
    # cut convention; no new IR membership analysis or annotation is created.
    h1=[];h2=[]
    unions={}
    for c in d.chrom.unique():
        intervals=[tuple(map(int,line.split()[1:3])) for line in (OLD/f'metadata/ir_arm_union_bed/{c}_ir_arm_union.bed').read_text().splitlines() if line]
        assert all(intervals[i-1][1]<=intervals[i][0] for i in range(1,len(intervals)))
        unions[c]=([a for a,b in intervals],intervals)
    for r in d.itertuples():
        starts,regions=unions[r.chrom]
        hits=[]
        for cut in [r.breakpoint1_0based_cut,r.breakpoint2_0based_cut]:
            i=bisect.bisect_right(starts,cut)-1;hits.append(i>=0 and cut<=regions[i][1])
        h1.append(hits[0]);h2.append(hits[1])
    h1=np.array(h1);h2=np.array(h2)
    assert np.array_equal((h1|h2).astype(int),d.any_arm) and np.array_equal((h1&h2).astype(int),d.both_arm)
    assert set(maps.event_id)==set(d.loc[d.same_ir_paired_arm==1,'event_id'])
    lookup=d.set_index('event_id');joined=maps.join(lookup[['sample_id','chrom','breakpoint1_0based_cut','breakpoint2_0based_cut']],on='event_id',rsuffix='_event')
    assert (joined.sample_id==joined.sample_id_event).all() and (joined.chrom==joined.chrom_event).all()
    assert ((joined.left_start_0based<=joined.breakpoint1_0based_cut)&(joined.breakpoint1_0based_cut<=joined.left_end_0based)&(joined.right_start_0based<=joined.breakpoint2_0based_cut)&(joined.breakpoint2_0based_cut<=joined.right_end_0based)).all()
    old=pd.read_csv(OLD/'compact/cohort_inversions.primary.tsv',sep='\t');conf=d[d.confidence_status=='both_confident']
    assert len(conf)==4738 and set(conf.event_id)==set(old.event_id)
    oldmaps=pd.read_csv(OLD/'results/inversion_ir_mapping.tsv',sep='\t')
    cm=maps[maps.event_id.isin(conf.event_id)]
    assert set(zip(oldmaps.event_id,oldmaps.chrom,oldmaps.ir_raw_call_id))==set(zip(cm.event_id,cm.chrom,cm.ir_raw_call_id))
    counts=d.groupby(['chrom','breakpoint1_0based_cut','breakpoint2_0based_cut']).sample_id.nunique().reset_index(name='n_carriers')
    diagnostic=[]
    for c,part in counts.groupby('chrom',sort=False):
        coords=part[['breakpoint1_0based_cut','breakpoint2_0based_cut']].to_numpy();length=coords[:,1]-coords[:,0]
        dist,idx=cKDTree(coords).query(coords,k=min(30,len(coords)),p=np.inf)
        for i in range(len(coords)):
            nearest=np.nan;compatible_j=None
            for distance,j in zip(dist[i,1:],idx[i,1:]):
                # Similar span and ≥90% reciprocal overlap prevent tiny nearby
                # independent inversions from masquerading as coordinate jitter.
                overlap=min(coords[i,1],coords[j,1])-max(coords[i,0],coords[j,0])
                if min(length[i],length[j])>=.9*max(length[i],length[j]) and overlap>=.9*max(length[i],length[j]):
                    nearest=int(distance);compatible_j=int(j);break
            diagnostic.append(dict(chrom=c,left_cut=int(coords[i,0]),right_cut=int(coords[i,1]),n_carriers_exact_pair=int(part.n_carriers.iloc[i]),nearest_compatible_chebyshev_distance_bp=nearest,span_bp=int(length[i]),n_neighbor_candidates_inspected=min(29,len(coords)-1)))
    jitter=pd.DataFrame(diagnostic);jitter.to_csv(EXP/'results/breakpoint_jitter_diagnostic.tsv',sep='\t',index=False,na_rep='NA')
    available=jitter.nearest_compatible_chebyshev_distance_bp.dropna()
    summary=dict(records=len(d),individuals=N,reference='CHM13v2/hs1 autosomes',confidence_counts=d.confidence_status.value_counts().to_dict(),existing_ir_record_counts={k:int(d[k].sum()) for k in ['any_arm','both_arm','same_ir_paired_arm']},paired_mapping_rows=len(maps),exact_geometry_nodes=len(counts),exact_pairs_with_inconsistent_record_ir_categories=int((d.assign(category=np.where(d.same_ir_paired_arm,'paired',np.where(d.any_arm,'associated','none'))).groupby(['chrom','breakpoint1_0based_cut','breakpoint2_0based_cut']).category.nunique()>1).sum()),genotype_counts=d.genotype.value_counts().to_dict(),fully_called_carrier_genotypes=int(d.genotype.str.fullmatch('[01][|/][01]').sum()),partially_missing_carrier_genotypes=int(d.genotype.str.contains('\\.').sum()),alternate_allele_frequency='not computed: per-inversion reference/noncarrier genotypes and callability denominator absent; 1685 carrier records have a missing homolog; geometry clusters do not establish a common sequence-resolved allele',existing_cross_individual_clustering='exact breakpoint representations only; prior overlap groups cluster IR calls and are ineligible as inversion allele units',jitter_diagnostic='nearest among 29 nonidentical geometry candidates with similar span and ≥90% reciprocal overlap; not known biological allele matches; NA when no compatible candidate in this search',jitter_n_compatible=len(available),jitter_quantiles={str(q):float(available.quantile(q)) for q in [.1,.25,.5,.75,.9,.95]},jitter_n_within={str(t):int((available<=t).sum()) for t in [1,5,10,25,50,100,250,500,1000]},all_input_validation_checks_passed=True)
    (EXP/'metadata/input_validation.json').write_text(json.dumps(summary,indent=2)+'\n')
    paths=[path,BROAD/'compact/cohort_inversions.pass.tsv',BROAD/'metadata/samples_used.tsv',BROAD/'results/inversion_ir_mapping_with_confidence.tsv',OLD/'compact/cohort_inversions.primary.tsv',OLD/'results/inversion_ir_mapping.tsv',BROAD/'README.md',BROAD/'metadata/parameters.json',BROAD/'results/exact_breakpoint_representation_support.tsv']+sorted((OLD/'metadata/ir_arm_union_bed').glob('*.bed'))
    records=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),use='existing input, read only') for p in paths]
    pd.DataFrame(records).to_csv(EXP/'metadata/source_manifest.tsv',sep='\t',index=False)
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
