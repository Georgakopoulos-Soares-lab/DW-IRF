import pandas as pd, numpy as np
from pathlib import Path
p=Path(__file__).resolve().parents[1]
r=pd.read_csv(p/'scores/chr22.loci.tsv.gz',sep='\t').query("track=='primate17' and mode=='track_callable'")
old=pd.read_csv(p/'inputs/original_chr22.tsv.gz',sep='\t')
j=r.merge(old,on='ir_id',validate='one_to_one');assert len(j)==len(r)==len(old)>0
for k in ['left','right','spacer']:
 assert np.array_equal(j[k+'_n'],j[k+'_scored_bases'])
 np.testing.assert_allclose(j[k+'_sum'],j[k+'_phyloP_sum'],rtol=1e-9,atol=2e-5,equal_nan=True)
print('PASS: chr22 primary 17-way scores and counts match historical output on',len(j),'loci')
