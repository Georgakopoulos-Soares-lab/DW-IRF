import os
os.environ.setdefault('WORK','/work');os.environ.setdefault('SCRATCH','/scratch')
from pilot import *
base=P/'validation/corrected'
m={(r['locus'],r['species']):r for r in read(base/'independent.orthology_mapping.tsv')}
h={r['locus']:r for r in read(P/'results/selected_human_loci.tsv')}
rows=[]
for r in read(base/'independent.architecture_classifications.tsv'):
 if not r['state'].startswith('INVERTED'):continue
 k=r['locus'],r['species'];a=m[k];b=h[k[0]]
 lo,hi=int(a['start']),int(a['end']);s,t,u,v=[int(r[x]) for x in ('block1_start','block1_end','block2_start','block2_end')]
 rows.append(dict(locus=k[0],species=k[1],chrom=a['chrom'],human_left=int(b['le'])-int(b['ls']),human_right=int(b['re'])-int(b['rs']),human_spacer=r['human_spacer'],core_left=t-s,core_right=v-u,inter_core=u-t,bracket_span=hi-lo,left_core_offset=s-lo,right_core_offset=hi-v,query1_coverage=r['query1_coverage'],query2_coverage=r['query2_coverage'],native_spacer='',native_status='not checked',copy_warning=max(abs(s-lo),abs(hi-v))>20000))
write(P/'validation/orthology_revision/core_geometry_review.tsv',rows)
print(*[x for x in rows if x['locus']=='P014'],sep='\n')
