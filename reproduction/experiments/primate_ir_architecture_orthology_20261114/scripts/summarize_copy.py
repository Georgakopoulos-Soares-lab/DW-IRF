import os
os.environ.setdefault('WORK','/work');os.environ.setdefault('SCRATCH','/scratch')
from pilot import *
from collections import Counter
from statistics import median
out=P/'validation/copy_orthology'
rows=read(out/'copy_classifications.tsv')
native={(r['locus'],r['species']):r for r in read(P/'validation/orthology_revision/random/native_geometry.tsv')}
ev=read(out/'candidate_evidence.tsv')
stats=[]
for r in rows:
 key=r['locus'],r['species']
 x=native.get(key)
 if x:
  matches=int(x['matches']);r['native_matches_containing_80pct_of_both_cores']=matches
  if matches==1:r.update({k:v for k,v in x.items() if k.startswith('native_')})
 for t in 'LR':
  accepted=[x for x in ev if (x['locus'],x['species'],x['arm'])==(*key,t) and x['reason']=='local support']
  if accepted:
   for k in ('chrom','start','end','strand','coverage','identity','up_start','up_end','down_start','down_end','reciprocal','scale'):r[t+'_'+k]=accepted[0][k]
write(out/'geometry_and_transitions.tsv',rows)
random=[r for r in rows if r['locus'].startswith('P')];assert len(random)==90 and len({(r['locus'],r['species']) for r in random})==90
for sp in ['all']+species:
 a=[r for r in random if sp=='all' or r['species']==sp]
 stats.append(dict(species=sp,n=len(a),broad=sum(int(r['broad_groups'])>0 for r in a),left=sum(r['L_copy_count']=='1' for r in a),right=sum(r['R_copy_count']=='1' for r in a),both=sum(r['both_copies']=='True' for r in a),
  old_inverted=sum(r['old_state'].startswith('INVERTED') for r in a),copy_inverted=sum(r['state'].startswith('INVERTED') for r in a),inverted_without_copy=sum(r['pair_homology'].startswith('INVERTED') and not r['state'].startswith('INVERTED') for r in a),
  direct=sum(r['state']=='DIRECT_PAIR' for r in a),multicopy=sum(r['state']=='MULTICOPY_COMPLEX' for r in a),unresolved=sum(r['state']=='UNRESOLVED' for r in a),losses=0))
write(out/'summary.tsv',stats);print(stats[0])
print('loci with both copies:',len({r['locus'] for r in random if r['both_copies']=='True'}))
h={r['locus']:r for r in read(P/'results/selected_human_loci.tsv')}
for yes in (True,False):
 ids={r['locus'] for r in random if r['both_copies']=='True'}; a=[h[k] for k in sorted({r['locus'] for r in random}) if (k in ids)==yes]
 if a:print('any both',yes,len(a),[median(f(x) for x in a) for f in (lambda x:min(int(x['le'])-int(x['ls']),int(x['re'])-int(x['rs'])),lambda x:int(x['rs'])-int(x['le']),lambda x:float(x['identity']))])
for r in rows:
 if r['locus']=='C034' or (r['locus'],r['species'])==('P014','chimpanzee'):print(*(r[k] for k in ('locus','species','L_copy_count','R_copy_count','state','pair_homology')))
