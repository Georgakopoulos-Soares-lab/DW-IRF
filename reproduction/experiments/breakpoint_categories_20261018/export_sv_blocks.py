#!/usr/bin/env python3
"""Export original per-callset event counts for tumor-block bootstrap."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

p=argparse.ArgumentParser()
p.add_argument('--source',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args()
def read(path):
    with path.open() as f:yield from csv.DictReader(f,delimiter='\t')
callsets={int(r['callset_index']):r for r in read(a.source/'derived/callsets.tsv')}
broad={}
for r in read(a.source/'results/raw/broad/file_level_observed.tsv'):
    if r['orientation_stratum']!='all':continue
    k=(int(r['callset_index']),r['metric'])
    assert k not in broad
    broad[k]=(int(r['positive_events']),int(r['total_events']))
paired=defaultdict(int)
seen=set()
for path in sorted((a.source/'results/raw/paired').glob('observed.*.file.tsv')):
    for r in read(path):
        if r['orientation_stratum']!='all':continue
        k=(r['chrom'],int(r['callset_index']))
        assert k not in seen
        seen.add(k)
        paired[k[1]]+=int(r['paired_events'])
rows=[]
for idx,cs in sorted(callsets.items()):
    if int(cs['events_all'])==0:
        assert (idx,'any_arm_breakpoint') not in broad and paired[idx]==0
        any_n=both_n=denom=denom2=0
    else:
        any_n,denom=broad[idx,'any_arm_breakpoint']
        both_n,denom2=broad[idx,'both_breakpoints_in_arms']
    assert denom==denom2==int(cs['events_all'])
    assert 0<=paired[idx]<=both_n<=any_n<=denom
    rows.append(dict(callset_index=idx,tumor_index=int(cs['tumor_index']),
                     total_events=denom,any_events=any_n,both_events=both_n,
                     paired_events=paired[idx]))
assert len(rows)==6636 and len({r['tumor_index'] for r in rows})==5387
assert sum(r['total_events'] for r in rows)==2335956
assert sum(r['paired_events'] for r in rows)==31706
a.output.parent.mkdir(parents=True,exist_ok=True)
with a.output.open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
print('Exported original counts for',len(rows),'callsets and 5387 tumors:',a.output)
