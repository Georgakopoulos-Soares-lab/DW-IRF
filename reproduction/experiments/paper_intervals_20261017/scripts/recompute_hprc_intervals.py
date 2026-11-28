#!/usr/bin/env python3
"""Recompute HPRC null percentiles; observed statistics have no reported CI."""
import csv,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
DATA=ROOT/'figures/data/hprc_snv/data'
OUT=Path(__file__).resolve().parents[1]/'results'
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
genome=read(DATA/'genomewide.tsv');chrom=read(DATA/'by_chrom.tsv')
gn=read(DATA/'genomewide_null_iterations.tsv');cn=read(DATA/'chromosome_null_iterations.tsv')
ps=read(DATA/'per_sample.tsv');checks=[]
archive=OUT/'hprc_snv_observed_bootstrap_archived.tsv'
if not archive.exists():
 old=[dict(scope=r.get('chrom','genomewide'),**{k:r.get(k,'NA') for k in ['observed_ci95_low','observed_ci95_high','observed_ci_method','observed_bootstrap_seed']}) for r in genome+chrom]
 write(archive,old)
for i,r in enumerate(genome+chrom):
 c=r.get('chrom','genomewide')
 null=gn if c=='genomewide' else [v for v in cn if v['chrom']==c]
 vals=np.array([float(v['enrichment_individual_mean']) for v in null])
 assert len(vals)==1000 and np.isfinite(vals).all()
 lo,hi=np.quantile(vals,[.025,.975],method='linear');mean=vals.mean()
 assert np.allclose([mean,lo,hi],[float(r['null_mean']),float(r['null_ci_2.5']),float(r['null_ci_97.5'])],atol=1e-12,rtol=1e-12)
 x=np.array([float(v['enrichment']) for v in ps if (v['scope']=='genomewide' if c=='genomewide' else v['scope']=='chromosome' and v['chrom']==c)])
 assert len(x)==230 and np.isfinite(x).all()
 assert np.isclose(x.mean(),float(r['enrichment_individual_mean']),rtol=1e-12)
 r.update(null_mean=str(mean),**{'null_ci_2.5':str(lo),'null_ci_97.5':str(hi)},
          null_ci95_low=str(lo),null_ci95_high=str(hi),null_interval_method='2.5th-97.5th percentiles of 1000 existing circular shifts',
          observed_ci95_low='NA',observed_ci95_high='NA',observed_ci_method='Not reported: fixed observed statistic; intervals apply to circular null only',observed_bootstrap_seed='NA')
 checks.append(dict(scope=c,null_iterations=1000,null_mean=mean,null_95_low=lo,null_95_high=hi,observed_ci95_low='NA',observed_ci95_high='NA',observed_interval_reported=False,original_null_summary_reproduced=True))
write(DATA/'genomewide.tsv',genome);write(DATA/'by_chrom.tsv',chrom)
write(OUT/'hprc_snv_interval_audit.tsv',checks)
write(DATA/'interval_audit.tsv',checks)
methods=json.loads((DATA/'interval_methods.json').read_text())
for key in ['bootstrap_replicates','bootstrap_seed_base']:methods.pop(key,None)
methods.update(observed_interval='Not reported; observed values are point statistics',observed_interval_reported=False,missing_interval_representation='NA in TSV; NaN in plots; missing endpoints are omitted, never replaced by zero',archived_observed_bootstrap_results=str(archive.relative_to(ROOT)))
(DATA/'interval_methods.json').write_text(json.dumps(methods,indent=2)+'\n')
print(json.dumps(checks[0],indent=2))
