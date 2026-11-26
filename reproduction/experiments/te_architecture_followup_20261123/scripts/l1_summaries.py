"""Memory-bounded summaries of locus80 arm occurrences and unique genomic coverage."""
import json
import numpy as np
import pandas as pd
from common import EXP, OLD, GEOM, LABELS, SIZES, ARM, bed, merge, intersect, bp, table
import duckdb

con=duckdb.connect(str(EXP/'data/architecture.duckdb'))
con.execute("SET memory_limit='2GB'")
con.execute('SET threads=1')
con.execute('SET preserve_insertion_order=false')
con.execute(f"SET temp_directory='{EXP}/data/duckdb_spill'")
expected=set(SIZES)
files=list((EXP/'data/architecture').glob('*.arms.tsv.gz'))
assert {p.name.split('.')[0] for p in files}==expected,'All chromosomes must finish first'
if not con.execute("SELECT count(*) FROM information_schema.tables WHERE table_name='arms'").fetchone()[0]:
    con.execute(f"""CREATE TABLE arms AS SELECT *,focal_bp::DOUBLE/length AS focal_fraction,
        all_l1_bp::DOUBLE/length AS all_l1_fraction,max_copy_bp::DOUBLE/length AS max_copy_fraction,
        focal_bp>=top_repeat_bp AS top_subfamily FROM read_csv_auto('{EXP}/data/architecture/*.arms.tsv.gz',delim='\\t',header=true,union_by_name=true)""")
    con.execute(f"""CREATE TABLE pairs AS SELECT *,left_end-left_start AS left_length,
        right_end-right_start AS right_length,
        least(left_bp::DOUBLE/(left_end-left_start),right_bp::DOUBLE/(right_end-right_start)) AS min_fraction,
        CASE WHEN opposite_copies=1 AND least(left_bp::DOUBLE/(left_end-left_start),right_bp::DOUBLE/(right_end-right_start))>=0.5 THEN 'both_arms_majority'
        WHEN opposite_copies=1 AND least(left_bp::DOUBLE/(left_end-left_start),right_bp::DOUBLE/(right_end-right_start))>=0.1 THEN 'both_arms_mixed'
        ELSE 'limited_or_one_sided' END AS overlap_proxy
        FROM read_csv_auto('{EXP}/data/architecture/*.pairs.tsv.gz',delim='\\t',header=true,union_by_name=true)""")
con.execute(f"COPY arms TO '{EXP}/results/l1_subfamily_arm_lengths.parquet' (FORMAT PARQUET, COMPRESSION ZSTD)")
con.execute(f"COPY pairs TO '{EXP}/results/l1_pair_occupancy.parquet' (FORMAT PARQUET, COMPRESSION ZSTD)")
print('loaded',con.execute('SELECT count(*) FROM arms').fetchone(),con.execute('SELECT count(*) FROM pairs').fetchone(),flush=True)
con.execute('CREATE OR REPLACE TABLE pair_primary AS SELECT * FROM pairs WHERE false')
for chrom in SIZES:
    con.execute("""INSERT INTO pair_primary SELECT * FROM pairs WHERE chrom=?
        QUALIFY row_number() OVER(PARTITION BY ir_id ORDER BY min_fraction DESC,left_bp+right_bp DESC,subfamily)=1""",[chrom])

summary=[]
conditions={'any_overlap':'true'}
for threshold in [.25,.5,.75]:
    conditions[f'substantial_{threshold:g}']=f'focal_fraction>={threshold}'
    conditions[f'dominant_{threshold:g}']=f'focal_fraction>={threshold} AND top_subfamily'
for category,condition in conditions.items():
    query=f"""SELECT subfamily,count(*) AS arm_occurrences,count(distinct ir_id) AS representative_loci,
       count(distinct (chrom,start,\"end\")) AS distinct_coordinate_arms,sum(cluster_size) AS cluster_weighted_arm_occurrences_proxy,
       avg(length) AS mean_length,median(length) AS median_length,
       quantile_cont(length,[.1,.25,.75,.9]) AS quantiles,max(length) AS max_length,
       avg((length>=2000)::INT) AS fraction_ge2kb,avg((length>=5000)::INT) AS fraction_ge5kb,
       avg((length>=10000)::INT) AS fraction_ge10kb,avg((length>=50000)::INT) AS fraction_ge50kb,
       avg((length>=100000)::INT) AS fraction_ge100kb,sum(length) AS summed_full_arm_bp
       FROM arms WHERE {condition} GROUP BY subfamily"""
    z=con.execute(query).df();q=np.array(z.pop('quantiles').to_list())
    z[['p10_length','p25_length','p75_length','p90_length']]=q
    z['category']=category;summary.append(z)
lengths=pd.concat(summary,ignore_index=True);table(lengths,'l1_subfamily_arm_lengths')

occupancy=con.execute("""SELECT subfamily,count(*) AS arms,median(focal_fraction) AS median_focal_fraction,
    avg(focal_fraction) AS mean_focal_fraction,quantile_cont(focal_fraction,[.1,.25,.75,.9]) AS quantiles,
    avg(all_l1_fraction) AS mean_any_l1_fraction,avg((max_copy_fraction>=.5)::INT) AS single_copy_majority_fraction,
    avg((focal_fraction>=.5 AND max_copy_fraction<.5)::INT) AS collective_only_majority_fraction,
    avg((focal_fraction<.1)::INT) AS focal_fraction_below10pct,
    avg((sd_bp>0)::INT) AS any_sd_fraction,avg((sd_bp::DOUBLE/length>=.5)::INT) AS majority_sd_fraction,
    avg((censat_bp>0)::INT) AS any_censat_fraction,
    avg(n_copies) AS mean_copies,median(n_copies) AS median_copies,
    median(max_tract_bp) AS median_largest_tract_bp,median(max_contiguous_bp) AS median_largest_contiguous_bp,
    median(max_copy_bp) AS median_largest_copy_bp
    FROM arms GROUP BY subfamily""").df()
q=np.array(occupancy.pop('quantiles').to_list());occupancy[['p10_fraction','p25_fraction','p75_fraction','p90_fraction']]=q
table(occupancy,'l1_arm_occupancy')

# Histograms retain each IR-arm occurrence; length distributions never average the two arms.
bins=[1000,2000,5000,10000,50000,100000,500000,2000000]
rows=[]
for label in LABELS:
    z=con.execute('SELECT length,focal_fraction,top_subfamily FROM arms WHERE subfamily=?',[label]).df()
    for category,keep in [('any_overlap',np.ones(len(z),dtype=bool)),('dominant_0.5',(z.focal_fraction>=.5)&z.top_subfamily)]:
        h,edges=np.histogram(z.loc[keep,'length'],bins=bins)
        for a,b,n in zip(edges[:-1],edges[1:],h):rows.append(dict(subfamily=label,category=category,length_start=a,length_end=b,arm_occurrences=int(n)))
table(pd.DataFrame(rows),'l1_arm_length_histogram')

sens=[]
filters={'all':'true','spacer_≥10kb':'spacer>=10000','spacer_≥100kb':'spacer>=100000','spacer_≥1Mb':'spacer>=1000000','autosomes':"chrom NOT IN ('chrX','chrY')",'sex':"chrom IN ('chrX','chrY')",'no_censat':'censat_bp=0','any_sd':'sd_bp>0','no_sd':'sd_bp=0','identity_<90':'identity<90','identity_≥90':'identity>=90','arms_<10kb':'length<10000','arms_≥10kb':'length>=10000'}
for name,condition in filters.items():
    z=con.execute(f"""SELECT subfamily,count(*) AS arm_occurrences,count(distinct ir_id) AS loci,
        median(length) AS median_arm_length,median(focal_fraction) AS median_focal_fraction,
        avg((focal_fraction>=.5)::INT) AS fraction_majority,
        avg((focal_fraction>=.5 AND top_subfamily)::INT) AS fraction_dominant
        FROM arms WHERE {condition} GROUP BY subfamily""").df();z['sensitivity']=name;sens.append(z)
table(pd.concat(sens,ignore_index=True),'l1_sensitivity_results')

pair_summary=con.execute("""SELECT subfamily,overlap_proxy,count(*) AS representative_loci,
    sum(cluster_size) AS cluster_weighted_raw_calls_proxy,median(left_length) AS median_left_length,
    median(right_length) AS median_right_length,median(spacer) AS median_spacer,
    median(min_fraction) AS median_min_arm_fraction,
    avg(((sd_left_bp>0) OR (sd_right_bp>0))::INT) AS any_sd_fraction,
    avg(((sd_left_bp::DOUBLE/left_length>=.5) AND (sd_right_bp::DOUBLE/right_length>=.5))::INT) AS both_majority_sd_fraction
    FROM pair_primary GROUP BY subfamily,overlap_proxy""").df()
# Whole-catalogue classes require actual arm-to-arm alignments, unavailable in the saved catalogue.
pair_summary['sequence_substrate_class']='unresolved_without_full_arm_alignment'
table(pair_summary,'l1_paired_substrate_classes')
orientation=con.execute("""SELECT subfamily,
    count(*) FILTER(WHERE min_fraction>=.5) AS both_majority_any_orientation,
    count(*) FILTER(WHERE min_fraction>=.5 AND opposite_copies=1) AS both_majority_opposite,
    count(*) FILTER(WHERE min_fraction>=.5 AND opposite_copies=1 AND spacer>=10000) AS both_majority_opposite_long_spacer
    FROM pairs GROUP BY subfamily""").df()
table(orientation,'l1_pair_majority_orientation_audit')

# Reproducible equal-size samples within subfamily and coordinate-occupancy strata.
con.execute('SET threads=1')
samples=[]
for label in LABELS:
    for proxy in ['both_arms_majority','both_arms_mixed','limited_or_one_sided']:
        n=con.execute('SELECT count(*) FROM pair_primary WHERE subfamily=? AND overlap_proxy=?',[label,proxy]).fetchone()[0]
        if not n:continue
        z=con.execute("SELECT * FROM pair_primary WHERE subfamily=? AND overlap_proxy=? ORDER BY hash(ir_id||subfamily||'20261123') LIMIT 8",[label,proxy]).df()
        z['sampling_stratum_N']=n;samples.append(z)
sample=pd.concat(samples,ignore_index=True)
sample['inclusion_probability']=sample.groupby(['subfamily','overlap_proxy']).ir_id.transform('size')/sample.sampling_stratum_N
sample.to_csv(EXP/'data/l1_alignment_sample.tsv',sep='\t',index=False)

# Shared bases can occur in several associated-arm masks. Preserve each label's union.
annotation={}
import csv,gzip
from collections import defaultdict
with gzip.open(OLD/'results/copy_inventory.tsv.gz','rt') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['subfamily'] not in LABELS or r['family']!='L1':continue
        k=(r['subfamily'],r['chrom']);annotation.setdefault(k,[]).extend(tuple(map(int,x.split(':'))) for x in r['blocks'].split(','))
annotation={k:merge(v) for k,v in annotation.items()}
reference=bed(ARM);all_arm_bp=sum(map(bp,reference.values()))
contributions=[];cumulative=[];union_by_label={};dom_union=defaultdict(list)
thresholds=[1000,2000,5000,10000,20000,50000,100000,200000,500000,2000000]
for label in LABELS:
    z=con.execute('SELECT chrom,start,"end",length,focal_bp FROM arms WHERE subfamily=?',[label]).df()
    total_sum=int(z.length.sum());total_count=len(z)
    unique=z.drop_duplicates(['chrom','start','end'])
    full_unique=sum(bp(merge(list(zip(v.start,v.end)))) for _,v in unique.groupby('chrom'))
    focal_unique=0;associated=defaultdict(list)
    for chrom,v in unique.groupby('chrom'):
        union=merge(list(zip(v.start,v.end)));associated[chrom]=union
        focal_unique+=bp(intersect(union,annotation.get((label,chrom),[])))
    union_by_label[label]=associated
    contributions.append(dict(subfamily=label,arm_occurrences=total_count,summed_full_arm_bp=total_sum,distinct_coordinate_arms=len(unique),unique_associated_arm_bp=full_unique,unique_focal_bp=focal_unique,fraction_all_ir_union=full_unique/all_arm_bp,focal_fraction_of_associated_union=focal_unique/full_unique,global_ir_arm_union_bp=all_arm_bp))
    for bound in thresholds:
        small=z[z.length<=bound];u=unique[unique.length<=bound]
        unique_bp=focal_bp=0
        for chrom,v in u.groupby('chrom'):
            union=merge(list(zip(v.start,v.end)));unique_bp+=bp(union)
            focal_bp+=bp(intersect(union,annotation.get((label,chrom),[])))
        cumulative.append(dict(subfamily=label,max_arm_length=bound,arms=len(small),summed_full_arm_bp=int(small.length.sum()),unique_arm_bp=unique_bp,unique_focal_bp=focal_bp,cumulative_arm_fraction=len(small)/total_count,cumulative_summed_base_fraction=small.length.sum()/total_sum,cumulative_unique_base_fraction=unique_bp/full_unique,cumulative_focal_base_fraction=focal_bp/focal_unique))
    p=con.execute("SELECT chrom,left_start,left_end,right_start,right_end FROM pairs WHERE subfamily=? AND min_fraction>=.5 AND opposite_copies=1",[label]).df()
    for chrom,v in p.groupby('chrom'):
        dom_union[chrom].extend(zip(v.left_start,v.left_end));dom_union[chrom].extend(zip(v.right_start,v.right_end))
    print('contribution',label,total_count,full_unique,flush=True)
table(pd.DataFrame(contributions),'l1_subfamily_contribution')
table(pd.DataFrame(cumulative),'l1_cumulative_contribution')

# At-least-two-label association coverage is explicitly nonexclusive.
multilabel=[]
for chrom in SIZES:
    events=[]
    for label,masks in union_by_label.items():
        for a,b in masks.get(chrom,[]):events.append((a,1));events.append((b,-1))
    events.sort();depth=0;prev=0;one=multiple=0
    for coordinate,change in events:
        if depth>=1:one+=coordinate-prev
        if depth>=2:multiple+=coordinate-prev
        depth+=change;prev=coordinate
    multilabel.append(dict(chrom=chrom,any_label_associated_bp=one,multi_label_associated_bp=multiple))
table(pd.DataFrame(multilabel),'l1_multilabel_coverage')

# Subfamily representation within a common mask of coordinate-majority opposite-copy pairs.
dom_union={c:merge(dom_union[c]) for c in SIZES}
mask_bp=sum(map(bp,dom_union.values()));age_rows=[]
for rank,label in enumerate(LABELS):
    genomic=sum(bp(annotation.get((label,c),[])) for c in SIZES)
    overlap=sum(bp(intersect(dom_union[c],annotation.get((label,c),[]))) for c in SIZES)
    age_rows.append(dict(subfamily=label,age_rank=rank,genomic_focal_bp=genomic,overlap_bp=overlap,dominated_proxy_arm_union_bp=mask_bp,enrichment=overlap/genomic/(mask_bp/sum(SIZES.values()))))
table(pd.DataFrame(age_rows),'l1_paired_majority_proxy_enrichment')
con.close()
