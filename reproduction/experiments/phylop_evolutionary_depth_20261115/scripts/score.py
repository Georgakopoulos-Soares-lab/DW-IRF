"""Exact chunked three-track scoring: one shared finite mask, no zoom sums."""
import argparse
from contextlib import ExitStack
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parents[1]
NAMES=('primate17','mammal241','vertebrate100')
REGIONS=(('left_start','left_end'),('right_start','right_end'),('left_end','right_start'))
def array(bw,ch,a,b):
    if bw.chroms(ch) is None:return np.full(b-a,np.nan)
    import pyBigWig
    x=np.asarray(bw.values(ch,a,b,numpy=bool(pyBigWig.numpy)),dtype=np.float64)
    if not len(x):return np.full(b-a,np.nan)
    assert len(x)==b-a
    return x
def prefix(x,mask):
    return np.r_[0.,np.cumsum(np.where(mask,x,0.))],np.r_[0,np.cumsum(mask,dtype=np.int64)]
def indexed(a,b,start,end):
    rows=np.flatnonzero((a<end)&(b>start))
    return rows,np.maximum(a[rows],start)-start,np.minimum(b[rows],end)-start
def domains(values):
    callable_by_track=[np.isfinite(x) for x in values]
    return callable_by_track,np.logical_and.reduce(callable_by_track)
def score_chrom(tracks,ch,size,loci,arms,chunk):
    sums=np.zeros((2,3,3,len(loci)));counts=np.zeros(sums.shape,dtype=np.int64)
    gs=np.zeros((2,3,2));gn=np.zeros(gs.shape,dtype=np.int64);gb=np.zeros(2,dtype=np.int64)
    armcoords=arms[['start','end']].to_numpy(dtype=np.int64).T
    regions=[tuple(loci[list(r)].to_numpy(dtype=np.int64).T) for r in REGIONS]
    for a in range(0,size,chunk):
        b=min(size,a+chunk)
        v=[array(t,ch,a,b) for t in tracks]; finite,common=domains(v)
        _,al,ar=indexed(*armcoords,a,b); arms_mask=np.zeros(b-a,dtype=bool)
        for l,r in zip(al,ar):arms_mask[l:r]=True
        gb += int(arms_mask.sum()),len(arms_mask)-int(arms_mask.sum())
        ix=[indexed(*r,a,b) for r in regions]
        for mode in range(2):
            for j,x in enumerate(v):
                support=finite[j] if mode==0 else common
                ps,pn=prefix(x,support)
                arm_sum=(ps[ar]-ps[al]).sum();arm_count=(pn[ar]-pn[al]).sum()
                gs[mode,j]+=arm_sum,ps[-1]-arm_sum;gn[mode,j]+=arm_count,pn[-1]-arm_count
                for k,(rows,l,h) in enumerate(ix):
                    sums[mode,j,k,rows]+=ps[h]-ps[l];counts[mode,j,k,rows]+=pn[h]-pn[l]
    assert np.array_equal(counts[1,0],counts[1,1]) and np.array_equal(counts[1,1],counts[1,2])
    assert np.array_equal(gn[1,0],gn[1,1]) and np.array_equal(gn[1,1],gn[1,2])
    assert (counts[1]<=counts[0]).all() and (gn[1]<=gn[0]).all()
    out=[]; genome=[]
    for i,mode in enumerate(('track_callable','common_sites')):
        for j,track in enumerate(NAMES):
            f=pd.DataFrame(dict(ir_id=loci.ir_id,mode=mode,track=track))
            for k,r in enumerate(('left','right','spacer')):
                f[r+'_sum']=np.where(counts[i,j,k]>0,sums[i,j,k],np.nan)
                f[r+'_n']=counts[i,j,k]
            out.append(f)
            for k,r in enumerate(('arms','nonarms')):
                genome.append(dict(chrom=ch,mode=mode,track=track,region=r,genomic_bp=gb[k],scored_bp=gn[i,j,k],score_sum=gs[i,j,k]))
    return pd.concat(out,ignore_index=True),pd.DataFrame(genome)
def main():
    import pyBigWig
    p=argparse.ArgumentParser();p.add_argument('--chrom');p.add_argument('--chunk',type=int,default=2_000_000);a=p.parse_args()
    out=P/'scores';out.mkdir(exist_ok=True)
    c=pd.read_csv(P/'cohort_manifest.tsv.gz',sep='\t')
    arm=pd.read_csv(P/'inputs/arms.bed.gz',sep='\t',names=['chrom','start','end'])
    sizes=pd.read_csv(P/'inputs/hg38.chrom.sizes',sep='\t',names=['chrom','size']).set_index('chrom')['size']
    m=pd.read_csv(P/'track_manifest.tsv',sep='\t').set_index('track')
    with ExitStack() as st:
        ts=[st.enter_context(pyBigWig.open(str(P/'inputs'/m.loc[n,'url'].split('/')[-1]))) for n in NAMES]
        for ch in ([a.chrom] if a.chrom else sizes.index):
            ir=out/f'{ch}.loci.tsv.gz';g=out/f'{ch}.genome.tsv'
            if ir.exists() and g.exists():continue
            size=int(sizes[ch]);assert all(t.chroms(ch) in (None,size) for t in ts)
            loc=c[c.chrom==ch].reset_index(drop=True); masks=arm[arm.chrom==ch]
            assert (loc.left_start>=0).all() and (loc.right_end<=size).all()
            assert (loc.left_start<loc.left_end).all() and (loc.left_end<=loc.right_start).all() and (loc.right_start<loc.right_end).all()
            assert (masks.start>=0).all() and (masks.end<=size).all() and (masks.start<masks.end).all()
            assert (masks.start.to_numpy()[1:]>=masks.end.to_numpy()[:-1]).all()
            r,h=score_chrom(ts,ch,size,loc,masks,a.chunk)
            assert h.groupby(['mode','track']).genomic_bp.sum().eq(size).all()
            assert (h.scored_bp<=h.genomic_bp).all()
            gi=g.with_suffix('.tmp');ri=ir.with_suffix('.tmp')
            r.to_csv(ri,sep='\t',index=False,compression='gzip');h.to_csv(gi,sep='\t',index=False)
            ri.replace(ir);gi.replace(g);print(ch,size,len(loc),flush=True)
if __name__=='__main__':main()
