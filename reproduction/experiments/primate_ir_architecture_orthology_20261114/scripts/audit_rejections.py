import os
os.environ.setdefault('WORK','/work');os.environ.setdefault('SCRATCH','/scratch')
from pilot import *
from collections import Counter
o=P/'validation/original'
sample={r['locus']:r for r in read(P/'results/selected_human_loci.tsv')[:15]}
m={(r['locus'],r['species']):r for r in read(o/'orthology_mapping.tsv')}
a=read(o/'architecture_classifications.tsv');out=[]
for sp in species:
 hits=paf(o/f'{sp}.paf')
 for row in [r for r in a if r['species']==sp]:
  id=row['locus'];w=m[id,sp];result=dict(row)
  for t in 'LR':
   allh=hits[id+t];good=[h for h in allh if h[4]>=.7 and h[5]>=.8]
   result[t+'_all_hits']=len(allh);result[t+'_coverage_fail']=sum(h[4]<.7 for h in allh);result[t+'_identity_fail']=sum(h[4]>=.7 and h[5]<.8 for h in allh)
   if w['chrom']:
    lo,hi=int(w['start']),int(w['end']);local=[h for h in good if h[0]==w['chrom']]
    for p in (0,20000):
     result[f'{t}_qualified_padding_{p}']=sum(lo-p<=h[1]<h[2]<=hi+p for h in local)
  if w['chrom']:
   raw={t:[h for h in hits[id+t] if h[0]==w['chrom'] and lo<=h[1]<h[2]<=hi and h[4]>=.7 and h[5]>=.8] for t in 'LR'}
   blocks=sorted(distinct(raw['L']+raw['R']),key=lambda h:h[1])
   if len(blocks)==2:
    a0,b0=blocks
    def support(z,hh):
     return [h for h in hh if ov(z[1],z[2],h[1],h[2])>=.8*min(z[2]-z[1],h[2]-h[1])]
    phase=[(support(a0,h),support(b0,h)) for h in raw.values()]
    same={u[0][3]==v[0][3] for u,v in phase if u and v}
    result['shared_query_detail']='overlapping representatives' if b0[1]<a0[2] else 'no arm covers both' if not same else 'phase disagreement' if len(same)>1 else 'passed'
    result['independent_lr_possible']=any(support(u,raw['L']) and support(v,raw['R']) for u,v in [(a0,b0),(b0,a0)]) and b0[1]>=a0[2]
  out.append(result)
assert len(out)==90
write(P/'validation/original/rejection_breakdown.tsv',out)
print(Counter(r['reason'] for r in out))
print('bounded padding adds qualifying hits in',sum(any(r.get(t+'_qualified_padding_20000',0)>r.get(t+'_qualified_padding_0',0) for t in 'LR') for r in out),'comparisons')

print(Counter(r.get('shared_query_detail') for r in out if r['reason']=='no shared consistent two-copy alignment'))
print('independent L/R supported among shared-query rejects:',sum(r.get('independent_lr_possible',False) for r in out if r['reason']=='no shared consistent two-copy alignment'))
