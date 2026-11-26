import os,json,csv
from pathlib import Path
from dataclasses import asdict
from collections import Counter
from split_flanks import *
from pilot import read,write,species
p=Path(__file__).resolve().parents[1];out=p/'validation/orthology_revision';out.mkdir(exist_ok=True)
base=p/'validation/corrected'; old=p/'validation/original'
orig={(r['locus'],r['species']):r for r in read(old/'architecture_classifications.tsv')}
m={(r['locus'],r['species']):r for r in read(base/'independent.orthology_mapping.tsv')}
rows=[]; evidence=[]
for kind,src,rs in [('random',old,read(base/'independent.architecture_classifications.tsv')),('control',p/'validation/controls',read(p/'validation/controls/independent.architecture_classifications.tsv'))]:
 for sp in species:
  hits=load(src/f'{sp}.paf')
  for r in (x for x in rs if x['species']==sp):
   id=r['locus'];key=id,sp;groups,anchors,overflow=inventory(hits,id)
   def simple(h):return all(len(h[k])==1 for k in ('up_chain','down_chain'))
   candidates=[g[0] for g in groups]; has_split=any(not simple(a) for a in candidates)
   status='unchanged'; reason=r['reason']
   if overflow or len(groups)>1:status='competing flank placements'
   elif reason=='no collinear flank pair':
    status='split/fragmented flank alignments' if has_split else ('inconsistent flank orientation/order' if any(a and b for a,b in anchors) else 'missing or weak flank anchors')
   elif reason=='conflicting flank scales':status='competing flank placements'
   elif reason=='fewer than two qualifying blocks':status='missing arm homology'
   elif 'reciprocal' in reason:status='other: reciprocal anchor failure'
   elif 'target pair lacks' in reason:status='other: target pair coverage/identity/orientation'
   if kind=='random' and orig[key]['reason']=='no shared consistent two-copy alignment':shared=True
   else:shared=False
   rows.append(dict(cohort=kind,locus=id,species=sp,baseline_state=r['state'],baseline_reason=reason,diagnosis=status,placement_groups=len(groups),split_candidate=has_split,shared_query_reject=shared,baseline_confidence=r['orthology_confidence']))
   evidence.append(dict(cohort=kind,locus=id,species=sp,overflow=overflow,alternatives=[[{k:([asdict(s) for s in v] if k.endswith('_chain') else v) for k,v in a.items()} for a in g] for g in groups]))
write(out/'placement_audit.tsv',rows)
with (out/'candidate_chains.jsonl').open('w') as f:
 for r in evidence:f.write(json.dumps(r)+'\n')
u=[r for r in rows if r['cohort']=='random' and r['baseline_state']=='UNRESOLVED'];assert len(u)==75
for name,rr in [('unresolved',u),('unrescued_shared',[r for r in u if r['shared_query_reject']])]:
 c=Counter(r['diagnosis'] for r in rr);write(out/f'{name}_breakdown.tsv',[dict(reason=k,n=v) for k,v in c.items()]);print(name,c)
print([r for r in rows if (r['locus'],r['species']) in [('C034','siamang'),('P014','chimpanzee')]])
