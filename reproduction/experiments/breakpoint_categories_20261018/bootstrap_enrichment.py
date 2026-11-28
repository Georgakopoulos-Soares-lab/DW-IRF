#!/usr/bin/env python3
"""Block-bootstrap CIs for enrichment only; retain fixed null means and observed rates."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'figures/data'
E=Path(__file__).resolve().parent
B=5000
SEED=20261018
METRICS=['any_arm_breakpoint','both_breakpoints_in_arms_without_same_ir_pair','same_ir_paired_arm_breakpoint']

for offset,bundle in enumerate(['tcga_cna','tcga_sv','hprc_inversions']):
    data=P/bundle/'data'
    summary=pd.read_csv(data/'breakpoint_categories.tsv',sep='\t').set_index('metric').loc[METRICS]
    if bundle=='tcga_cna':
        source=data/'patient_blocks.npz'
        with np.load(source) as archive:
            raw=archive['genomewide__all_lengths']
            x=np.column_stack([raw[:,0],raw[:,1],raw[:,3]-raw[:,4],raw[:,4]])
        assert x[:,0].sum()==22991924 and len(x)==8529
        point=x[:,1:].sum(axis=0)/x[:,0].sum()
        block_unit='patient; all original aliquots and CNA events retained within block'
    elif bundle=='tcga_sv':
        source=data/'breakpoint_category_callset_blocks.tsv'
        raw=pd.read_csv(source,sep='\t')
        raw=raw[raw.total_events>0].copy()
        rates=pd.DataFrame(dict(tumor_index=raw.tumor_index,
                                any=raw.any_events/raw.total_events,
                                nonpaired=(raw.both_events-raw.paired_events)/raw.total_events,
                                paired=raw.paired_events/raw.total_events))
        x=rates.groupby('tumor_index',sort=True)[['any','nonpaired','paired']].mean().to_numpy()
        assert len(x)==5387
        point=x.mean(axis=0)
        block_unit='tumor; original arithmetic mean of callset rates within tumor'
    else:
        source=data/'per_sample.tsv'
        raw=pd.read_csv(source,sep='\t');raw=raw[raw.size_bin=='all_ge_50bp']
        n=raw.pivot(index='sample_id',columns='metric',values='positive_events')
        d=raw.pivot(index='sample_id',columns='metric',values='denominator_events')['any_arm']
        x=np.column_stack([n.any_arm/d,(n.both_arm-n.same_ir_paired_arm)/d,n.same_ir_paired_arm/d])
        assert len(x)==231
        point=x.mean(axis=0)
        block_unit='individual; original equal-individual inversion-rate estimator'
    assert np.isfinite(x).all() and (x>=0).all()
    tolerance=5e-7 if bundle=='tcga_sv' else 1e-12
    discrepancy=np.max(np.abs(point-summary.observed_value.to_numpy()))
    assert discrepancy<tolerance,(bundle,discrepancy)
    rng=np.random.default_rng(SEED+offset)
    observed_boot=[]
    for start in range(0,B,64):
        w=rng.multinomial(len(x),np.full(len(x),1/len(x)),size=min(64,B-start))
        sums=w@x
        observed_boot.append(sums[:,1:]/sums[:,[0]] if bundle=='tcga_cna' else sums/len(x))
    ratio_boot=np.concatenate(observed_boot)/summary.null_mean.to_numpy()
    assert ratio_boot.shape==(B,3) and np.isfinite(ratio_boot).all()
    np.savez_compressed(data/'breakpoint_category_ratio_bootstrap_draws.npz',
                        metrics=np.array(METRICS),ratio_draws=ratio_boot,
                        seed=np.array(SEED+offset))
    lo,hi=np.quantile(ratio_boot,[.025,.975],axis=0,method='linear')
    summary['ratio_ci95_low']=lo;summary['ratio_ci95_high']=hi
    summary['ratio_bootstrap_replicates']=B;summary['ratio_bootstrap_seed']=SEED+offset
    summary['ratio_bootstrap_blocks']=len(x)
    summary['ratio_interval_method']='Block percentile bootstrap of original estimator / fixed circular-null mean'
    summary['ratio_bootstrap_unit']=block_unit
    summary.reset_index().to_csv(data/'breakpoint_categories.tsv',sep='\t',index=False,na_rep='NA')
    audit=dict(status='PASS',replicates=B,seed=SEED+offset,blocks=len(x),block_unit=block_unit,
               observed_values_preserved=True,observed_CIs_reported=False,
               null_interval='Central 95% reference range across 1000 original circular shifts',
               enrichment_interval='95% block-bootstrap percentile CI conditional on fixed null mean; not a joint patient/null uncertainty interval',
               point_reconciliation_max_absolute_difference=float(discrepancy),
               point_reconciliation_tolerance=tolerance,
               source=str(source.relative_to(ROOT)),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
               definitions='Same-IR opposite-arm events excluded from both-arm complement before bootstrapping')
    (data/'breakpoint_category_enrichment_intervals.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(bundle,'ratio intervals:',list(zip(summary.observed_to_expected_ratio,lo,hi)),flush=True)
