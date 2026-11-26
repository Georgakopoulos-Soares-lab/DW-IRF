"""Independent numerical and interval checks for the two follow-up analyses."""
import csv
import gzip
import json
import numpy as np
import pandas as pd
from collections import defaultdict
from common import EXP, OLD, SIZES, LABELS, Index, merge, bp
import duckdb
checks=[]
def check(name,condition,detail=''):
    assert condition,(name,detail)
    checks.append(dict(check=name,status='PASS',detail=detail))

# Half-open boundaries, nested annotations, adjacent fragments, and opposite-arm separation.
m=merge([(10,20),(15,25),(25,30),(12,14)])
check('merge_nested_and_adjacent',m==[(10,30)])
ix=Index(m)
check('half_open_endpoints',ix.count(0,10)==0 and ix.count(10,11)==1 and ix.count(30,31)==0 and ix.count(19,26)==7)
check('spacer_never_added_to_arm_union',bp(merge([(0,1000),(5000,6000)]))==2000)

external=pd.read_csv(EXP/'data/external_pairs.annotated.tsv.gz',sep='\t')
check('external_source_count',len(external)==627559)
check('external_pair_unique',external.duplicated(['chrom','left_start','left_end','right_start','right_end']).sum()==0)
check('external_opposite_strands',((external.strand1=='+')&(external.strand2=='-')).all())
check('external_minimum_span',external.min_len.min()>=200)
check('external_strata_partition',int((external.min_len<400).sum()+((external.min_len>=400)&(external.min_len<1000)).sum()+(external.min_len>=1000).sum())==len(external))

# Independent old-copy block masks must reproduce all new per-arm overlap counts.
masks=defaultdict(lambda:defaultdict(list))
with gzip.open(OLD/'results/copy_inventory.tsv.gz','rt') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['family'] not in ('Alu','L1'):continue
        blocks=[tuple(map(int,x.split(':'))) for x in r['blocks'].split(',')]
        masks[r['chrom']][r['family']].extend(blocks)
        if r['subfamily'] in LABELS:masks[r['chrom']][r['subfamily']].extend(blocks)
indices={c:{lab:Index(merge(v)) for lab,v in z.items()} for c,z in masks.items()}
for _,r in external.sample(n=1000,random_state=20261123).iterrows():
    index=indices[r.chrom]['Alu']
    assert index.count(r.left_start,r.left_end)==r.left_alu_bp
    assert index.count(r.right_start,r.right_end)==r.right_alu_bp
check('external_1000_pairs_independent_Alu_blocks',True)

con=duckdb.connect();con.execute("SET memory_limit='1GB'");con.execute('SET threads=1')
path=EXP/'results/l1_subfamily_arm_lengths.parquet'
con.execute(f"CREATE VIEW arms AS SELECT * FROM read_parquet('{path}')")
z=con.execute("SELECT * FROM arms ORDER BY hash(ir_id||side||subfamily||'audit') LIMIT 240").df()
for r in z.itertuples():
    assert indices[r.chrom][r.subfamily].count(r.start,r.end)==r.focal_bp
    assert indices[r.chrom]['L1'].count(r.start,r.end)==r.all_l1_bp
check('l1_240_arms_independent_annotation_masks',True)
invalid=con.execute('SELECT count(*) FROM arms WHERE focal_bp<=0 OR focal_bp>all_l1_bp OR all_l1_bp>length OR max_copy_bp>focal_bp OR max_tract_bp>max_copy_bp OR max_contiguous_bp>focal_bp OR abs(focal_fraction-focal_bp::DOUBLE/length)>1e-12').fetchone()[0]
check('all_l1_rows_bounds_and_fractions',invalid==0)
lengths=pd.read_csv(EXP/'results/l1_subfamily_arm_lengths.tsv',sep='\t')
check('per_arm_summary_matches_parquet',int(lengths[lengths.category=='any_overlap'].arm_occurrences.sum())==con.execute('SELECT count(*) FROM arms').fetchone()[0])
check('retained_arms_at_least_1kb',con.execute('SELECT min(length) FROM arms').fetchone()[0]>=1000)

for file in ['alu_enrichment_comparison','alu_length_identity_stratification']:
    z=pd.read_csv(EXP/f'results/{file}.tsv',sep='\t')
    recomputed=z.overlap_bp/z.alu_bp/(z.arm_bp/z.genome_bp)
    check(file+'_four_denominators',np.allclose(z.enrichment,recomputed,rtol=1e-12))
    check(file+'_bootstrap_intervals_finite',np.isfinite(z[['chromosome_ci_low','chromosome_ci_high']]).all().all())
old=pd.read_csv(OLD/'results/clade_enrichment.tsv',sep='\t')
prior=old.query("universe=='all_primary' and scope=='all' and spacer_set=='all_spacers' and group=='Alu'").iloc[0]
new=pd.read_csv(EXP/'results/alu_enrichment_comparison.tsv',sep='\t').query("catalogue=='DW-IRF' and universe=='all_primary' and label=='Alu'").iloc[0]
check('original_DW_Alu_exact_reproduction',new.arm_bp==prior.arm_bp and new.overlap_bp==prior.overlap_bp and np.isclose(new.enrichment,prior.fold,rtol=1e-12))
cum=pd.read_csv(EXP/'results/l1_cumulative_contribution.tsv',sep='\t')
for _,g in cum.groupby('subfamily'):
    for k in ['cumulative_arm_fraction','cumulative_summed_base_fraction','cumulative_unique_base_fraction','cumulative_focal_base_fraction']:
        assert (g[k].diff().dropna()>=-1e-12).all()
        assert np.isclose(g[k].iloc[-1],1)
check('cumulative_monotonic_and_complete',True)
seq=pd.read_csv(EXP/'results/l1_full_arm_sequence_validation.tsv',sep='\t')
check('sequence_sample_unique_representative_pairs',seq.ir_id.nunique()==len(seq))
check('no_unvalidated_positive_sequence_classes',((seq.sequence_substrate_class=='unresolved')|(seq.alignment_status=='supported')).all())
check('Alu_sequence_sample_short',pd.read_csv(EXP/'results/alu_sequence_validation.tsv',sep='\t').min_len.max()<400)
con.close()
pd.DataFrame(checks).to_csv(EXP/'results/validation_checks.tsv',sep='\t',index=False)
print(json.dumps(checks,indent=2))
