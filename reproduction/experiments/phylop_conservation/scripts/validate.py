"""Independent geometry, missing-score and saved-result checks."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import json,pickle,subprocess,tempfile,gzip
import numpy as np
import pandas as pd
from experiments.phylop_conservation.scripts.score_phylop import score_array,EXP,OUT
from experiments.phylop_conservation.scripts.analyze import eligible
from experiments.phylop_conservation.scripts.prepare_cohorts import overlap
from experiments.phylop_conservation.scripts.settings import require_batch
def synthetic_checks():
    values=np.array([0.,np.nan,2.,-1.,np.nan,0.,4.,np.nan])
    sums,cov=score_array(values,np.array([0,1,0,7]),np.array([1,2,8,8]))
    assert np.array_equal(cov,[1,0,5,0]) and np.allclose(sums,[0,0,5,0])
    imbalanced=pd.DataFrame(dict(left_coverage=[.99,.5,.8,.9],right_coverage=[.01,.5,.8,.8999],spacer_coverage=[1,.5,.8,1]))
    assert eligible(imbalanced,.5).tolist()==[False,True,True,True]
    assert eligible(imbalanced,.8).tolist()==[False,False,True,True]
    assert eligible(imbalanced,.9).tolist()==[False,False,False,False]
    assert not overlap([(10,20),(30,40)],20,30)
    assert overlap([(10,20),(30,40)],19,30)
    # Independent brute-force clustering, plus full-containment gene queries.
    rng=np.random.default_rng(31);calls=[]
    for i in range(120):
        l=int(rng.integers(0,10000));size=int(rng.integers(1000,2000));r=l+size+int(rng.integers(0,5000))
        calls.append((f'v{i}',l,l+size,r,r+size,float(rng.integers(0,10000))))
        if i%3==0:calls.append((f'd{i}',l+20,l+size-20,r+10,r+size-10,1.))
    def rec(a,b,c,d):return min(b,d)-max(a,c)>=.8*max(b-a,d-c)
    reps=[]
    for a in sorted(calls,key=lambda x:(-x[5],-(x[2]-x[1]+x[4]-x[3]),'chr1|'+x[0])):
        if not any(rec(a[1],a[2],b[1],b[2]) and rec(a[3],a[4],b[3],b[4]) for b in reps):reps.append(a)
    genes=[('A',0,7000),('B',7000,20000),('C',4000,12000)]
    with tempfile.TemporaryDirectory(prefix='phylop_validate_') as tmp:
        tmp=Path(tmp);source=tmp/'calls.tsv';gf=tmp/'genes.tsv'
        with source.open('w') as f:
            f.write('\t'.join(f'c{i}' for i in range(21))+'\n')
            for name,l,e,r,t,score in calls:
                row=[name,0,0,0,'chr1',l+1,e,r+1,t,e-l,t-r,0,(e-l+t-r)/2,r-e,90.,0.,score,'+/-',0,0,'kept']
                f.write('\t'.join(map(str,row))+'\n')
        gf.write_text('chrom\tstart\tend\tgene_id\n'+''.join(f'chr1\t{s}\t{e}\t{g}\n' for g,s,e in genes))
        subprocess.run([str(EXP/'representatives_runner'),str(source),str(gf),'chr1',str(tmp/'reps'),str(tmp/'same'),str(tmp/'counts')],check=True,capture_output=True)
        actual=pd.read_csv(tmp/'reps',sep='\t');same=pd.read_csv(tmp/'same',sep='\t');co=pd.read_csv(tmp/'counts',sep='\t').iloc[0]
        assert set(actual.ir_id)=={'chr1|'+a[0] for a in reps}
        assert actual.cluster_size.sum()==len(calls)
        expected={};both=0
        for name,l,e,r,t,_ in reps:
            gl={g for g,s,z in genes if s<=l and e<=z};gr={g for g,s,z in genes if s<=r and t<=z}
            both+=bool(gl and gr)
            if gl&gr:expected['chr1|'+name]=gl&gr
        assert int(co.both_arms_in_any_genes)==both
        assert {r.ir_id:set(r.same_gene_ids.split(';')) for r in same.itertuples()}==expected
    return dict(missing_bases_excluded=True,scored_zero_preserved=True,independent_arm_coverage=True,coverage_threshold_boundaries=True,exon_half_open_boundaries=True,cpp_clustering_matches_independent_brute_force=True,full_arm_gene_containment_matches_brute_force=True)
def saved_checks():
    d=pd.read_csv(OUT/'data/locus_scores.tsv.gz',sep='\t');a=pd.read_csv(OUT/'data/gene_assignments.tsv.gz',sep='\t');tests=pd.read_csv(OUT/'data/paired_tests.tsv',sep='\t')
    if (EXP/'annotation.pkl').exists():
        with (EXP/'annotation.pkl').open('rb') as f:annotation=pickle.load(f)
    else:
        with gzip.open(OUT/'data/annotation_subset.json.gz','rt') as f:annotation=json.load(f)
    assert d.ir_id.is_unique
    lookup=d.set_index('ir_id')
    for x in a.itertuples():
        r=lookup.loc[x.ir_id];g=annotation[x.gene_id]
        assert g['chrom']==r.chrom and g['start']<=r.left_start<r.left_end<=r.right_start<r.right_end<=g['end']
        assert g['start']<=r.left_end<=r.right_start<=g['end']
        introns=[(s,e) for s,e,_ in g['introns'] if s<=r.left_start and r.right_end<=e]
        assert bool(introns)==x.same_intron
        # Independent exhaustive exon union overlap check.
        assert x.strict_nonexonic==(not any(s<r.right_end and e>r.left_start for s,e in g['exons']))
    for region in ['left','right','spacer']:
        length=d[region+'_length'];count=d[region+'_scored_bases']
        assert ((count>=0)&(count<=length)).all()
        assert np.allclose(d.loc[length>0,region+'_coverage'],count[length>0]/length[length>0])
        assert d.loc[count==0,region+'_mean'].isna().all()
        assert d.loc[count==0,region+'_phyloP_sum'].isna().all()
        good=count>0
        assert np.allclose(d.loc[good,region+'_mean'],d.loc[good,region+'_phyloP_sum']/count[good])
    for t in [.5,.8,.9]:
        assert np.array_equal(d[f'passes_coverage_{int(100*t)}'],eligible(d,t))
    assert np.allclose(d.delta_phyloP,d.arm_mean-d.spacer_mean,equal_nan=True)
    good=d.passes_coverage_50
    assert np.allclose(d.loc[good,'arm_mean'],(d.loc[good,'left_phyloP_sum']+d.loc[good,'right_phyloP_sum'])/(d.loc[good,'left_scored_bases']+d.loc[good,'right_scored_bases']))
    counts=pd.read_csv(OUT/'data/context_counts_by_chromosome.tsv',sep='\t')
    assert counts.retained_calls.sum()==11768377
    assert counts.same_gene_irs.sum()==len(d)
    assert (counts.neither_arm_contained_in_gene+counts.one_arm_contained_in_gene+counts.both_arms_in_any_genes==counts.representative_irs).all()
    assert (counts.both_arms_different_genes_only+counts.same_gene_irs==counts.both_arms_in_any_genes).all()
    for r in tests.itertuples():
        context=np.ones(len(d),dtype=bool) if r.cohort=='same_gene' else d[r.cohort]
        part=d[context&eligible(d,r.coverage_threshold)]
        assert len(part)==r.n_irs and np.isclose(part.delta_phyloP.mean(),r.mean_delta)
    return dict(n_loci=len(d),n_gene_assignments=len(a),all_gene_and_spacer_coordinates_verified=True,all_intron_coordinates_verified=True,all_isoform_exon_overlap_verified=True,zero_coverage_means_are_NA=True,all_filter_counts_reconciled=True,arm_weighting_formula_verified=True)
def main():
    require_batch()
    result=dict(synthetic=synthetic_checks())
    if (OUT/'data/locus_scores.tsv.gz').exists():result['saved_results']=saved_checks()
    (OUT/'metadata/validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
