"""Small shared utilities; importing this module never writes files."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd

EXP=Path(__file__).resolve().parents[1]
ROOT=EXP.parents[1]
CONFIG=json.loads((EXP/'config.json').read_text())
PAV=ROOT/'experiments/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912'
ALLELES=ROOT/'experiments/hprc_inversion_frequency_by_ir_20261104/results'

def setup():
    for name in ['results','metadata','logs','preflight']:(EXP/name).mkdir(exist_ok=True)

def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()

def manifest(label,paths):
    rows=[dict(path=str(Path(p).resolve()),bytes=Path(p).stat().st_size,sha256=sha(p)) for p in paths]
    pd.DataFrame(rows).to_csv(EXP/'metadata'/f'{label}_inputs.tsv',sep='\t',index=False)

def write_table(name,rows):
    pd.DataFrame(rows).to_csv(EXP/'results'/name,sep='\t',index=False,na_rep='NA')

def ci(values):
    a=np.asarray(values,dtype=float)
    a=a[~np.isnan(a)]
    if not len(a):return float('nan'),float('nan')
    return tuple(np.quantile(a,[.025,.975],method='inverted_cdf'))

def chromosome_weights(seed=None):
    rng=np.random.default_rng(CONFIG['seed'] if seed is None else seed)
    return rng.multinomial(22,np.full(22,1/22),size=CONFIG['bootstrap_replicates'])

def chrom_index(values):
    return np.asarray([int(str(c)[3:])-1 for c in values],dtype=int)

def weighted_median_sorted(values,weights):
    total=weights.sum()
    if total==0:return np.nan
    c=np.cumsum(weights)
    lo=np.searchsorted(c,(total-1)//2+1)
    hi=np.searchsorted(c,total//2+1)
    return (values[lo]+values[hi])/2

def median_chrom_ci(frame,value='d_homology',seed=None):
    if frame.empty:return np.nan,np.nan
    f=frame.sort_values(value);a=f[value].to_numpy(float);idx=chrom_index(f.chrom)
    draws=[weighted_median_sorted(a,w[idx]) for w in chromosome_weights(seed)]
    return ci(draws)
