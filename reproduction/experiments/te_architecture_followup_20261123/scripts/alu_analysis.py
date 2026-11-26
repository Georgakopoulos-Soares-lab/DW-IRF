"""Audit the published paired coordinates and recompute unique-base Alu enrichments."""
import csv
import gzip
import hashlib
import json
import subprocess
from collections import defaultdict
import numpy as np
import pandas as pd
from common import EXP, OLD, GEOM, SIZES, ARM, merge, intersect, bp, bed, Index, table

source=EXP/'data/T2T_inverted_repeats.txt'
assert hashlib.sha256(source.read_bytes()).hexdigest()=='c22037b80c955a8f6b0c3e6b85bcd3ed4fb05f9c08de4294b38ed18066d5f6e2'
cols=['pair_id','start1','end1','strand1','reported_len1','id2','start2','end2','strand2','reported_len2','identity','reported_distance','consolidated_first','consolidated_last']
d=pd.read_csv(source,sep='\t',names=cols)
d['chrom']=d.pair_id.str.extract(r'^(chr[^i]+)')[0]
assert d.id2.str.extract(r'^(chr[^i]+)')[0].equals(d.chrom)
for k in ['start1','end1','start2','end2']:
    assert (d[k]%1==0).all()
    d[k]=d[k].astype('int64')
d['left_start']=d.start1-1;d['left_end']=d.end1
d['right_start']=d.start2-1;d['right_end']=d.end2
d['len1']=d.left_end-d.left_start;d['len2']=d.right_end-d.right_start
d['min_len']=d[['len1','len2']].min(axis=1)
d['spacer']=d.right_start-d.left_end
d['length_mismatch']=(d.len1!=d.reported_len1)|(d.len2!=d.reported_len2)
d['length_class']=pd.cut(d.min_len,bins=[199,399,999,np.inf],labels=['200–399','400–999','≥1000']).astype(str)
d['identity_class']=np.where(d.identity<90,'80–<90','≥90')
assert set(d.chrom)==set(SIZES)
assert ((d.left_start>=0)&(d.left_end>d.left_start)&(d.right_start>=0)&(d.right_end>d.right_start)&(d.left_end<=d.chrom.map(SIZES))&(d.right_end<=d.chrom.map(SIZES))).all()
assert ((d.strand1=='+')&(d.strand2=='-')&(d.spacer>=0)).all()
key=['chrom','left_start','left_end','right_start','right_end']
raw_audit = dict(source_pairs=len(d), coordinate_duplicate_pairs=int(d.duplicated(key).sum()), first_recorded_arm_lt1kb=int((d.reported_len1<1000).sum()), shorter_coordinate_arm_lt1kb=int((d.min_len<1000).sum()))
table(d[d.duplicated(key,keep=False)],'fernandez_luna_duplicate_pairs')
d = d.sort_values('identity',ascending=False,kind='stable').drop_duplicates(key).copy()
out=EXP/'data/external_by_chrom';out.mkdir(exist_ok=True)
support=[]
for chrom,z in d.groupby('chrom',sort=False):
    path=out/f'{chrom}.tsv'
    z[['pair_id','chrom','left_start','left_end','right_start','right_end']].to_csv(path,sep='\t',index=False)
    dst=out/f'{chrom}.support.tsv'
    if not dst.exists():
        with dst.open('w') as h:
            subprocess.run([str(EXP/'data/external_pair_support'),str(EXP/f'data/repeat_blocks/{chrom}.tsv'),str(path)],stdout=h,check=True)
    support.append(pd.read_csv(dst,sep='\t'))
d=d.merge(pd.concat(support,ignore_index=True),on='pair_id',validate='one_to_one')
d.to_csv(EXP/'data/external_pairs.annotated.tsv.gz',sep='\t',index=False,compression='gzip')

masks=defaultdict(lambda:defaultdict(list))
with gzip.open(OLD/'results/copy_inventory.tsv.gz','rt') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['family']!='Alu':continue
        blocks=[tuple(map(int,z.split(':'))) for z in r['blocks'].split(',')]
        masks[r['chrom']]['Alu'].extend(blocks)
        if r['subfamily'].startswith(('AluJ','AluS','AluY')):masks[r['chrom']][r['subfamily'][:4]].extend(blocks)
for chrom in SIZES:
    for label in ['Alu','AluJ','AluS','AluY']:masks[chrom][label]=merge(masks[chrom][label])
DW=bed(ARM)
dw_counts=pd.read_csv(GEOM/'results/loci_80/locus80_collapse_summary.tsv',sep='\t').set_index('chrom').input_calls
base=[];bychrom=[]
# The same primary chromosomes supply every annotation and coverage denominator.
def summarize(frame,cohort,kind='external',universe='all_primary',arm_override=None):
    chroms=list(SIZES) if universe=='all_primary' else [c for c in SIZES if c!='chrY'] if universe=='no_Y' else [c for c in SIZES if c not in ('chrX','chrY')]
    groups=dict(tuple(frame[frame.chrom.isin(chroms)].groupby('chrom'))) if frame is not None else {}
    records=[]
    for chrom in chroms:
        z=groups.get(chrom)
        intervals=[] if z is None else list(zip(z.left_start,z.left_end))+list(zip(z.right_start,z.right_end))
        union=arm_override.get(chrom,[]) if arm_override is not None else merge(intervals)
        for label in ['Alu','AluJ','AluS','AluY']:
            records.append(dict(catalogue=kind,cohort=cohort,universe=universe,chrom=chrom,label=label,pairs=0 if z is None else len(z),distinct_arm_intervals=0 if z is None else len(set(intervals)),arm_bp=bp(union),alu_bp=bp(masks[chrom][label]),overlap_bp=bp(intersect(union,masks[chrom][label])),genome_bp=SIZES[chrom]))
    bychrom.extend(records)
    f=pd.DataFrame(records)
    for label,z in f.groupby('label',sort=False):
        totals=z[['pairs','distinct_arm_intervals','arm_bp','alu_bp','overlap_bp','genome_bp']].sum().to_dict()
        totals.update(catalogue=kind,cohort=cohort,universe=universe,label=label)
        if arm_override is not None:
            totals['pairs']=int(dw_counts.reindex(chroms).sum())
            totals['distinct_arm_intervals']=np.nan
        totals['arm_fraction_alu']=totals['overlap_bp']/totals['arm_bp'] if totals['arm_bp'] else np.nan
        totals['genome_arm_fraction']=totals['arm_bp']/totals['genome_bp']
        totals['enrichment']=totals['overlap_bp']/totals['alu_bp']/totals['genome_arm_fraction'] if totals['arm_bp'] else np.nan
        if frame is not None:
            sub=frame[frame.chrom.isin(chroms)]
            totals.update(median_min_arm_length=sub.min_len.median(),median_identity=sub.identity.median(),identity_q10=sub.identity.quantile(.1),identity_q90=sub.identity.quantile(.9),pair_any_alu=int(((sub.left_alu_bp>0)|(sub.right_alu_bp>0)).sum()),pair_both_alu=int(((sub.left_alu_bp>0)&(sub.right_alu_bp>0)).sum()))
        base.append(totals)

for cohort,subset in [('≥200',d),('200–399',d[d.min_len<400]),('400–999',d[(d.min_len>=400)&(d.min_len<1000)]),('≥1000',d[d.min_len>=1000])]:
    summarize(subset,cohort)
    for label,where in [('identity_80–<90',subset.identity<90),('identity_≥90',subset.identity>=90),('spacer_<10kb',subset.spacer<10000),('spacer_≥10kb',subset.spacer>=10000)]:
        summarize(subset[where],f'{cohort};{label}')
for universe in ['no_Y','autosomes']:
    summarize(d,'≥200',universe=universe)
    summarize(d[d.min_len>=1000],'≥1000',universe=universe)
    summarize(None,'≥1000',kind='DW-IRF',universe=universe,arm_override=DW)
summarize(d[~d.length_mismatch],'≥200;consistent_lengths')
summarize(d[d.reported_len1>=1000],'≥1000;reported_first_arm')
summarize(None,'≥1000',kind='DW-IRF',arm_override=DW)
res=pd.DataFrame(base)
# Block bootstrap resamples chromosomes and recomputes all four denominators together.
rng=np.random.default_rng(20261123)
ch=pd.DataFrame(bychrom)
for idx,r in res.iterrows():
    frame=ch[(ch.catalogue==r.catalogue)&(ch.cohort==r.cohort)&(ch.universe==r.universe)&(ch.label==r.label)]
    a=frame[['overlap_bp','alu_bp','arm_bp','genome_bp']].to_numpy(float)
    draws=rng.multinomial(len(a),np.full(len(a),1/len(a)),size=2000)@a
    ratio=draws[:,0]/draws[:,1]/(draws[:,2]/draws[:,3])
    res.loc[idx,'chromosome_ci_low'],res.loc[idx,'chromosome_ci_high']=np.nanquantile(ratio,[.025,.975])
table(res,'alu_length_identity_stratification')
table(res[(res.cohort.isin(['≥200','≥1000']))],'alu_enrichment_comparison')
table(ch,'alu_enrichment_by_chromosome')

all_union={c:merge(list(zip(z.left_start,z.left_end))+list(zip(z.right_start,z.right_end))) for c,z in d.groupby('chrom')}
arm_bp=sum(map(bp,all_union.values()))
uncorrected_union=sum(bp(merge(list(zip(z.start1,z.end1))+list(zip(z.start2,z.end2)))) for _,z in d.groupby('chrom'))
audit=[('source_pairs',raw_audit['source_pairs'],627791),('coordinate_duplicate_pairs',raw_audit['coordinate_duplicate_pairs'],0),('deduplicated_pairs',len(d),None),('invalid_coordinates',0,0),('opposite_strand_pairs',len(d),None),('length_mismatch_records',d.length_mismatch.sum(),None),('first_recorded_arm_lt1kb',raw_audit['first_recorded_arm_lt1kb'],395079),('shorter_coordinate_arm_lt1kb',raw_audit['shorter_coordinate_arm_lt1kb'],None),('arm_union_bp',arm_bp,365728379),('uncorrected_source_start_union_bp',uncorrected_union,365728379),('primary_genome_bp',sum(SIZES.values()),None)]
table(pd.DataFrame(audit,columns=['metric','observed','published_or_expected']),'fernandez_luna_catalogue_audit')
table(d[d.length_mismatch],'fernandez_luna_coordinate_discrepancies')
support_rows=[]
for cohort,z in [('≥200',d),('200–399',d[d.min_len<400]),('400–999',d[(d.min_len>=400)&(d.min_len<1000)]),('≥1000',d[d.min_len>=1000])]:
    support_rows.append(dict(cohort=cohort,pairs=len(z),any_arm_alu=int(((z.left_alu_bp>0)|(z.right_alu_bp>0)).sum()),exactly_one_arm_alu=int(((z.left_alu_bp>0)^(z.right_alu_bp>0)).sum()),both_arms_alu=int(((z.left_alu_bp>0)&(z.right_alu_bp>0)).sum()),same_subfamily_opposite_annotations=int(z.compatible_opposite.sum()),same_subfamily_opposite_majority=int(z.compatible_majority.sum())))
table(pd.DataFrame(support_rows),'alu_pair_support')
# Short pairs with a unique selected strongest opposite same-label tract assignment.
candidates=d[(d.min_len<400)&(d.compatible_majority==1)&(~d.length_mismatch)].copy()
candidates['clade']=candidates.subfamily.str[:4]
samples=[]
for key,z in candidates.groupby(['clade','identity_class']):
    sample=z.sample(n=min(20,len(z)),random_state=20261123)
    sample=sample.assign(sampling_stratum_N=len(z),inclusion_probability=len(sample)/len(z))
    samples.append(sample)
pd.concat(samples).to_csv(EXP/'data/alu_alignment_sample.tsv',sep='\t',index=False)
print(res.query("universe=='all_primary' and label=='Alu' and cohort in ['≥200','200–399','400–999','≥1000']")[['catalogue','cohort','pairs','arm_bp','overlap_bp','enrichment']].to_string(index=False),flush=True)
