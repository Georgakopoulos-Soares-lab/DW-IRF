"""Prepare scientific source matrices; exported without changing paper figures."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import csv,gzip,json,hashlib,math,datetime
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[3]
EXP=Path(__file__).resolve().parents[1]
ORIENTATIONS=['++','+-','-+','--']
SEED=20261106
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def json_out(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def matrix(df):
    return [list(df.columns)]+[[None if pd.isna(x) else x.item() if isinstance(x,np.generic) else x for x in row] for row in df.itertuples(index=False,name=None)]
def aggregate(counts,denom,tumor):
    ok=denom>0;n_tumors=int(tumor.max())+1
    calls_per=np.bincount(tumor[ok],minlength=n_tumors);evaluable=calls_per>0
    weight=np.zeros(len(denom),dtype=float);weight[ok]=1/denom[ok]/calls_per[tumor[ok]]/evaluable.sum()
    rates=counts@weight
    obs=np.bincount(tumor[ok],weights=counts[0,ok]/denom[ok],minlength=n_tumors)[evaluable]/calls_per[evaluable]
    assert np.isclose(rates[0],obs.mean(),rtol=1e-12)
    return rates,obs,int(evaluable.sum()),int(ok.sum())
def main():
    sources=[ROOT/'figures/data/tcga_cna/data/breakpoint_genomewide.tsv',ROOT/'figures/data/tcga_cna/data/paired_genomewide.tsv',ROOT/'figures/data/tcga_sv/data/orientation.tsv']
    baseline={str(p.relative_to(ROOT)):sha(p) for p in sources}
    json_out(EXP/'metadata/source_hashes_before.json',baseline)
    # Fig 3C: retain all source records. No finer bins or interpolated points.
    rows=[]
    labels={'any_arm_breakpoint':'Any IR, any arm','both_breakpoints_in_arms':'Both breakpoints in arms (includes same-IR pairs)','exactly_one_breakpoint_in_arm':'Exactly one breakpoint in an arm','same_ir_paired_arm_breakpoint':'Same IR, opposite arms'}
    bins={'lt_100kb':(1,'<100 kb',0,100000,True,False),'100kb_1Mb':(2,'100 kb–1 Mb',100000,1000000,True,True),'1Mb_10Mb':(3,'>1–10 Mb',1000000,10000000,False,True),'10Mb_50Mb':(4,'>10–50 Mb',10000000,50000000,False,True),'gt_50Mb':(5,'>50 Mb',50000000,None,False,None),'all_lengths':(None,'All lengths',None,None,None,None)}
    for src in sources[:2]:
        df=pd.read_csv(src,sep='\t',float_precision='round_trip')
        for _,r in df.iterrows():
            order,label,lo,hi,loinc,hiinc=bins[r.length_stratum]
            d=dict(panel='3C',source_table=str(src.relative_to(ROOT)),length_bin_order=order,length_label=label,length_lower_bp=lo,length_upper_bp=hi,lower_inclusive=loinc,upper_inclusive=hiinc,metric_label=labels[r.metric],is_combined_gain_loss=r.cna_type=='all',is_length_curve_point=r.length_stratum!='all_lengths')
            d.update(r.to_dict());rows.append(d)
    cna=pd.DataFrame(rows).sort_values(['cna_type','metric','length_bin_order'],na_position='last')
    primary=cna[cna.is_combined_gain_loss&cna.is_length_curve_point]
    assert len(cna)==72 and len(primary)==20 and len(primary[['metric','length_stratum']].drop_duplicates())==20
    # Convenient wide layout for line plots: four existing curves and their ratio CIs.
    wide=[]
    for key in ['lt_100kb','100kb_1Mb','1Mb_10Mb','10Mb_50Mb','gt_50Mb']:
        part=primary[primary.length_stratum==key].set_index('metric');first=part.iloc[0]
        d={k:first[k] for k in ['length_bin_order','length_stratum','length_label','length_lower_bp','length_upper_bp','lower_inclusive','upper_inclusive']}
        for metric,r in part.iterrows():
            for name in ['observed_to_expected_ratio','ratio_ci95_low','ratio_ci95_high']:d[metric+'__'+name]=r[name]
        wide.append(d)
    # Fig 3F: one event per row in stored d output, true pair association only.
    cs=pd.read_csv(EXP/'inputs/callsets.tsv',sep='\t');assert len(cs)==6636 and cs.tumor_sample.nunique()==5387
    meta=json.loads((EXP/'inputs/export_metadata.json').read_text())
    assert sha(EXP/'inputs/callsets.tsv')==meta['callsets_sha256'];assert sha(EXP/'inputs/orientation_callset_paired_counts.tsv.gz')==meta['counts_sha256']
    x=np.zeros((1001,len(cs),4),dtype=np.int32);unknown=0
    with gzip.open(EXP/'inputs/orientation_callset_paired_counts.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            ori=r['orientation']
            if ori not in ORIENTATIONS:unknown+=int(r['paired_events']);continue
            k=int(r['iteration']),int(r['callset_index']),ORIENTATIONS.index(ori)
            assert x[k]==0;x[k]=int(r['paired_events'])
    assert unknown==0 and x[0].sum()==31706
    denom=np.column_stack([cs['events_intra_'+o].to_numpy(dtype=int) for o in ORIENTATIONS])
    assert np.all(x<=denom[None,:,:])
    tumor=cs.tumor_index.to_numpy(dtype=int)
    source_orientation=pd.read_csv(sources[2],sep='\t',float_precision='round_trip')
    source_orientation=source_orientation[(source_orientation.scope=='genome')&(source_orientation.metric=='same_ir_paired_arm_breakpoint')&(source_orientation.null_model=='circular_shift_null')].set_index('orientation_stratum')
    ref=[];reference_audit=[]
    for j,ori in enumerate(ORIENTATIONS):
        values,obs,nt,nc=aggregate(x[:,:,j],denom[:,j],tumor);r=source_orientation.loc[ori]
        assert int(x[0,:,j].sum())==int(r.observed_pooled_positive_events)
        assert int(denom[:,j].sum())==int(r.observed_pooled_total_events)
        assert nt==int(r.observed_evaluable_tumors)
        assert abs(values[0]-r.observed_tumor_weighted_value)<5.1e-7
        assert abs(values[1:].mean()-r.null_mean)<5.1e-9
        reference_audit.append(dict(orientation=ori,original_observed=float(r.observed_tumor_weighted_value),recovered_observed=float(values[0]),original_null_mean=float(r.null_mean),recovered_null_mean=float(values[1:].mean()),positive_events=int(x[0,:,j].sum()),total_events=int(denom[:,j].sum()),evaluable_tumors=nt))
        ref.append(dict(orientation=ori,observed_tumor_weighted_fraction=float(values[0]),observed_percent=float(values[0]*100),null_mean=float(values[1:].mean()),null_percent=float(values[1:].mean()*100),enrichment=float(values[0]/values[1:].mean()),observed_pooled_positive_events=int(x[0,:,j].sum()),observed_pooled_total_events=int(denom[:,j].sum()),evaluable_tumors=nt))
    results=[];draws=[];bootstrap={}
    for group,indices,label in [('same_sign',[0,3],'Same sign (++ and --)'),('opposite_sign',[1,2],'Opposite signs (+- and -+)')]:
        d=denom[:,indices].sum(axis=1);n=x[:,:,indices].sum(axis=2);values,obs,nt,nc=aggregate(n,d,tumor)
        null=values[1:];mean=float(null.mean());lo,hi=np.quantile(null,[.025,.975]);ratio=float(values[0]/mean)
        seed=SEED+len(results);rng=np.random.default_rng(seed);boots=[]
        for start in range(0,5000,100):
            ii=rng.integers(0,len(obs),size=(min(100,5000-start),len(obs)));boots.extend(obs[ii].mean(axis=1)/mean)
        bl,bh=np.quantile(boots,[.025,.975]);bootstrap[group]=np.asarray(boots)
        pooled_positive=int(n[0].sum());pooled_total=int(d.sum());pooled_null=n[1:].sum(axis=1)
        results.append(dict(panel='3F',orientation_group=group,orientation_label=label,metric='same_ir_paired_arm_breakpoint',scope='genome_intrachromosomal',null_model='circular_shift_null',observed_tumor_weighted_fraction=float(values[0]),observed_percent=float(values[0]*100),observed_evaluable_callsets=nc,observed_evaluable_tumors=nt,observed_pooled_positive_events=pooled_positive,observed_pooled_total_events=pooled_total,null_mean=mean,null_median=float(np.median(null)),null_p2_5=float(lo),null_p97_5=float(hi),null_mean_percent=mean*100,null_p2_5_percent=float(lo*100),null_p97_5_percent=float(hi*100),mean_null_pooled_positive_events=float(pooled_null.mean()),observed_to_expected_ratio=ratio,ratio_ci95_low=float(bl),ratio_ci95_high=float(bh),ratio_ci_method='5000 tumor-block percentile bootstrap; callsets averaged within tumor; denominator fixed at combined 1000-shift null mean',bootstrap_replicates=5000,bootstrap_seed=seed,p_empirical_enrichment=float((1+(null>=values[0]).sum())/1001),null_iterations=1000,aggregation='Pool member-orientation integer counts within callset; mean of evaluable callset rates within tumor; mean across evaluable tumors',orientation_interpretation='Raw BEDPE orientation group; not a confirmed SV class'))
        up=(1+int((null>=values[0]).sum()))/1001;down=(1+int((null<=values[0]).sum()))/1001
        results[-1].update(p_empirical_depletion=down,p_empirical_two_sided=min(1,2*min(up,down)))
        for k,v in enumerate(null,1):draws.append(dict(orientation_group=group,iteration=k,seed=20260910+k,null_tumor_weighted_fraction=float(v),null_percent=float(v*100),null_pooled_positive_events=int(pooled_null[k-1]),pooled_total_events=pooled_total))
    combined=pd.DataFrame(results)
    assert int(combined.observed_pooled_positive_events.sum())==31706
    assert int(combined.observed_pooled_total_events.sum())==int(denom.sum())
    payload=[dict(name='fig3C_CNA_length_all_source_points',sheet='CNA source',matrix=matrix(cna)),dict(name='fig3C_CNA_length_combined_gain_loss_wide',sheet='CNA wide',matrix=matrix(pd.DataFrame(wide))),dict(name='fig3F_SV_combined_orientations',sheet='Combined orientations',matrix=matrix(combined)),dict(name='fig3F_SV_original_four_orientations',sheet='Original orientations',matrix=matrix(pd.DataFrame(ref))),dict(name='fig3F_SV_combined_null_iterations',sheet='Orientation null draws',matrix=matrix(pd.DataFrame(draws)))]
    json_out(EXP/'inputs/export_matrices.json',payload)
    json_out(EXP/'metadata/original_orientation_reproduction.json',dict(status='PASS',checks=reference_audit,serialization_tolerance='Original cohort values serialized to 6 significant figures; integer-count recount retained at full precision.',combined_event_count=31706,unknown_paired_records=unknown,new_enrichment_permutations=0))
    np.savez_compressed(EXP/'inputs/combined_orientation_ratio_bootstrap.npz',**bootstrap)
    json_out(EXP/'metadata/analysis_methods.json',dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),fig3C='All 54 records from supplied breakpoint_genomewide plus 18 same-IR records from paired_genomewide; no new bins, interpolation, smoothing or plots.',fig3F='Combine ++/-- and +-/ -+ by pooling original per-callset integer counts before the existing aggregation hierarchy. Original 1000 stored circular-shift iterations recovered exactly at integer count level.',confidence_intervals='Full central 95% circular-null ranges; 5000 whole-tumor bootstrap CI on enrichment, conditional on fixed combined null mean. No CI for observed percentages.',original_files_unchanged=all(sha(ROOT/k)==h for k,h in baseline.items()),data_only=True,new_figures=0,new_IR_scans=0,new_enrichment_permutations=0))
    print(combined[['orientation_label','observed_percent','null_mean_percent','observed_to_expected_ratio','ratio_ci95_low','ratio_ci95_high']].to_string(index=False),flush=True)
if __name__=='__main__':main()
