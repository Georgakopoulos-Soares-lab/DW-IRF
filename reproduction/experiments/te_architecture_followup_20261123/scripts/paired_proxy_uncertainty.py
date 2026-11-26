"""Chromosome bootstrap for the focal-subfamily majority-pair representation trend."""
import csv,gzip,sys
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.stats import rankdata,spearmanr
from common import EXP,OLD,SIZES,LABELS,merge,intersect,bp,table
import duckdb
if '--from-components' in sys.argv:
    d=pd.read_csv(EXP/'results/l1_paired_proxy_by_chromosome.tsv',sep='\t')
else:
    con=duckdb.connect();con.execute("SET memory_limit='1GB'");con.execute('SET threads=1')
    p=EXP/'results/l1_pair_occupancy.parquet'
    z=con.execute(f"SELECT chrom,left_start,left_end,right_start,right_end FROM read_parquet('{p}') WHERE min_fraction>=.5 AND opposite_copies=1").df();con.close()
    masks={}
    for chrom,g in z.groupby('chrom'):
        masks[chrom]=merge(list(zip(g.left_start,g.left_end))+list(zip(g.right_start,g.right_end)))
    annotations=defaultdict(list)
    with gzip.open(OLD/'results/copy_inventory.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['family']=='L1' and r['subfamily'] in LABELS:
                annotations[r['chrom'],r['subfamily']].extend(tuple(map(int,x.split(':'))) for x in r['blocks'].split(','))
    rows=[]
    for chrom in SIZES:
        for rank,label in enumerate(LABELS):
            annotation=merge(annotations[chrom,label]);mask=masks.get(chrom,[])
            rows.append(dict(chrom=chrom,subfamily=label,age_rank=rank,annotation_bp=bp(annotation),overlap_bp=bp(intersect(annotation,mask)),arm_bp=bp(mask),genome_bp=SIZES[chrom]))
    d=pd.DataFrame(rows);table(d,'l1_paired_proxy_by_chromosome')
a=d.pivot(index='chrom',columns='subfamily',values='annotation_bp').reindex(columns=LABELS).to_numpy(float)
o=d.pivot(index='chrom',columns='subfamily',values='overlap_bp').reindex(columns=LABELS).to_numpy(float)
rng=np.random.default_rng(20261123);w=rng.multinomial(len(a),np.full(len(a),1/len(a)),size=5000)
values=(w@o)/(w@a)
# Arm/genome ratio is common to every label in each draw and cannot change ranks.
ranks=rankdata(values,axis=1);ranks-=ranks.mean(axis=1,keepdims=True)
age=rankdata(np.arange(len(LABELS)));age-=age.mean()
rho=(ranks@age)/(np.linalg.norm(ranks,axis=1)*np.linalg.norm(age))
observed=spearmanr(np.arange(len(LABELS)),o.sum(axis=0)/a.sum(axis=0)).statistic
lo,hi=np.quantile(rho,[.025,.975])
table(pd.DataFrame([dict(analysis='pooled_coordinate_majority_opposite_copy_mask',n_subfamilies=len(LABELS),spearman_age_vs_enrichment=observed,chromosome_ci_low=lo,chromosome_ci_high=hi,bootstrap_draws=len(rho),evidence='coordinate proxy; conditional on annotated focal-subfamily majority in both arms')]),'l1_proxy_age_trend')
