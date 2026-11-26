"""Full-resolution SAME-GENE scoring, on TACC or using bounded local ranges."""
import sys
sys.dont_write_bytecode=True
import json,importlib.metadata
from contextlib import contextmanager
import numpy as np
import pandas as pd
import pyBigWig
from experiments.phylop_conservation.scripts.settings import ROOT,EXP,OUT,BIGWIG,CHROMS,LOCAL,require_batch

@contextmanager
def open_track():
    server=process=None
    if LOCAL:
        from experiments.phylop_conservation.scripts.bounded_track import RangeCache,proxy
        server,process=proxy(RangeCache());location=f'http://127.0.0.1:{server.server_port}/track.bw'
    else:location=str(BIGWIG)
    try:
        with pyBigWig.open(location) as bw:yield bw
    finally:
        if process is not None:
            process.terminate();process.join();server.server_close()
            cache=RangeCache()
            error=cache.path/'last_error.txt'
            if error.exists():raise RuntimeError(error.read_text())
            (OUT/'metadata/phylop_range_manifest.json').write_text(json.dumps(cache.manifest(),indent=2)+'\n')

def score_array(values,starts,ends):
    """Missing bases contribute neither a score nor a scored-base denominator."""
    values=np.asarray(values,dtype=np.float64);finite=np.isfinite(values)
    sums=np.r_[0.,np.cumsum(np.where(finite,values,0.),dtype=np.float64)]
    covered=np.r_[np.int64(0),np.cumsum(finite,dtype=np.int64)]
    return sums[ends]-sums[starts],covered[ends]-covered[starts]

def main():
    require_batch()
    df=pd.read_csv(OUT/'data/same_gene_loci.tsv.gz',sep='\t')
    spans=pd.read_csv(EXP/'merged_scoring_spans.bed',sep='\t',names=['chrom','start','end'])
    score_dir=EXP/'scores';score_dir.mkdir(exist_ok=True)
    missing_chromosomes=[]
    with open_track() as bw:
        missing_chromosomes=[c for c in df.chrom.unique() if bw.chroms(c) is None]
        expected=json.loads((EXP/'hg38_chrom_sizes.json').read_text())
        for c in df.chrom.unique():
            target=score_dir/f'{c}.tsv.gz'
            track_size=bw.chroms(c)
            if track_size is not None:assert track_size==expected[c],(c,track_size,expected[c])
            if target.exists():continue
            rows=[];part=df[df.chrom==c]
            if track_size is None:
                for r in part.itertuples():
                    row=dict(ir_id=r.ir_id)
                    for name in ['left','right','spacer']:
                        length=getattr(r,name+'_length')
                        row.update({name+'_phyloP_sum':np.nan,name+'_scored_bases':0,name+'_coverage':0. if length else np.nan,name+'_mean':np.nan})
                    rows.append(row)
                pd.DataFrame(rows).to_csv(target,sep='\t',index=False,compression='gzip',na_rep='NA')
                pd.DataFrame(columns=['ir_id','region','direct_sum','prefix_sum','direct_scored_bases','prefix_scored_bases','passed']).to_csv(score_dir/f'{c}.validation.tsv',sep='\t',index=False)
                print(c,'absent from phyloP track; all region means NA and coverage zero',flush=True)
                continue
            for reg in spans[spans.chrom==c].itertuples():
                loc=part[(part.left_start>=reg.start)&(part.right_end<=reg.end)]
                values=bw.values(c,int(reg.start),int(reg.end),numpy=True)
                if len(values)==0:values=np.full(reg.end-reg.start,np.nan)
                assert len(values)==reg.end-reg.start
                per={}
                for name,s,e in [('left','left_start','left_end'),('right','right_start','right_end'),('spacer','left_end','right_start')]:
                    starts=loc[s].to_numpy(dtype=np.int64)-reg.start;ends=loc[e].to_numpy(dtype=np.int64)-reg.start
                    per[name]=score_array(values,starts,ends)
                for i,r in enumerate(loc.itertuples()):
                    row=dict(ir_id=r.ir_id)
                    for name in per:
                        length=getattr(r,name+'_length');total=per[name][0][i];cov=int(per[name][1][i])
                        row.update({name+'_phyloP_sum':float(total) if cov else np.nan,name+'_scored_bases':cov,name+'_coverage':cov/length if length else np.nan,name+'_mean':float(total)/cov if cov else np.nan})
                    rows.append(row)
            scores=pd.DataFrame(rows);assert len(scores)==len(part) and scores.ir_id.is_unique
            independent=[];lookup=scores.set_index('ir_id')
            for r in part.sample(min(5,len(part)),random_state=31).itertuples():
                for region,start,end in [('left',r.left_start,r.left_end),('right',r.right_start,r.right_end),('spacer',r.left_end,r.right_start)]:
                    if end==start:continue
                    direct=bw.stats(c,int(start),int(end),type='sum',exact=True)[0]
                    coverage=bw.stats(c,int(start),int(end),type='coverage',exact=True)[0]
                    saved=lookup.loc[r.ir_id];n=int(round(coverage*(end-start))) if coverage is not None else 0
                    assert n==saved[region+'_scored_bases']
                    if n:assert np.isclose(direct,saved[region+'_phyloP_sum'],rtol=1e-7,atol=1e-5),(r.ir_id,region,direct,saved[region+'_phyloP_sum'])
                    independent.append(dict(ir_id=r.ir_id,region=region,direct_sum=direct,prefix_sum=saved[region+'_phyloP_sum'],direct_scored_bases=n,prefix_scored_bases=int(saved[region+'_scored_bases']),passed=True))
            pd.DataFrame(independent).to_csv(score_dir/f'{c}.validation.tsv',sep='\t',index=False,na_rep='NA',float_format='%.15g')
            scores.to_csv(target,sep='\t',index=False,compression='gzip',na_rep='NA',float_format='%.15g')
            print(c,len(scores),'same-gene loci scored',flush=True)
    independent=pd.concat([pd.read_csv(score_dir/f'{c}.validation.tsv',sep='\t') for c in df.chrom.unique()],ignore_index=True)
    independent.to_csv(OUT/'data/independent_score_validation.tsv',sep='\t',index=False,na_rep='NA',float_format='%.15g')
    remote_size=json.loads((EXP/'inputs.json').read_text())['remote_bytes'] if LOCAL else BIGWIG.stat().st_size
    (OUT/'metadata/phylop_track.json').write_text(json.dumps(dict(path='remote HTTP byte ranges' if LOCAL else str(BIGWIG),url='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP17way/hg38.phyloP17way.bw',track='17-way primate phyloP, human + 16 other primates',remote_file_bytes=remote_size,full_file_downloaded=not LOCAL,download_location='bounded temporary local range cache' if LOCAL else 'TACC scratch/work',reader='pyBigWig '+pyBigWig.__version__,resolution='full-resolution values, no zoom summaries, no whole-file bedGraph conversion',missing='excluded from sums and scored-base denominators; zero coverage gives NA',missing_chromosomes=missing_chromosomes,software={m:importlib.metadata.version(m) for m in ['numpy','pandas','scipy','matplotlib','pyBigWig']}),indent=2)+'\n')
if __name__=='__main__':main()
