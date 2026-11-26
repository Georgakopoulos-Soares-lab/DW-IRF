import os,tempfile
from pathlib import Path
os.environ.update(WORK='/work',SCRATCH='/scratch')
from pilot import ov,choose,label,distinct
from sample import select
def h(s,e,d='+',c='chr1'):return c,s,e,d,1.,.99,60
assert ov(0,1000,1000,2000)==0
assert choose([h(0,10)],[h(20,30)])
assert choose([h(20,30,'-')],[h(0,10,'-')])
assert not choose([h(0,10)],[h(20,30,c='chr2')])
assert len(choose([h(0,10),h(10,15)],[h(20,30)]))==2
assert len(distinct([h(0,1000),h(50,1050),h(3000,4000)]))==2
assert label(h(0,1000),h(11000,12000,'-'),10000,1000,1000,2)=='INVERTED_PAIR_CONSERVED'
assert label(h(0,1000,'-'),h(41000,42000),10000,1000,1000,2)=='INVERTED_PAIR_REMODELED'
assert label(h(0,1000,'-'),h(11000,12000,'-'),10000,1000,1000,2)=='DIRECT_PAIR'
assert label(h(0,1000),h(900,1900,'-'),10000,1000,1000,2)=='UNRESOLVED'
with tempfile.TemporaryDirectory() as d:
 p=Path(d)/'f.tsv';p.write_text('id\tn_calls\n'+''.join(f'{i}\t1\n' for i in range(100)))
 assert select(p,n=15)==select(p,n=15) and len({r['id'] for r in select(p,n=15)[0]})==15
print('PASS: overlap, flank order/ambiguity, block deduplication, orientation, remodeling, overlap rejection and sampling')
