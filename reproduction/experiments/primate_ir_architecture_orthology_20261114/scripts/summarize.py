import os
os.environ.setdefault('WORK','/work');os.environ.setdefault('SCRATCH','/scratch')
from pilot import *
from collections import Counter
import math,statistics
def wilson(k,n):
 if not n:return ''
 p=k/n;z=1.96;d=1+z*z/n;c=(p+z*z/(2*n))/d;e=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
 return f'{max(0,c-e):.6f},{min(1,c+e):.6f}'
a=read(P/'results/architecture_classifications.tsv');m=read(P/'results/orthology_mapping.tsv');out=[]
for sp in species:
 r=[x for x in a if x['species']==sp];o=[x for x in m if x['species']==sp];assert len(r)==len(o)==200
 states=Counter(x['state'] for x in r);conf=Counter(x['confidence'] for x in o)
 inv=states['INVERTED_PAIR_CONSERVED']+states['INVERTED_PAIR_REMODELED'];paired=inv+states['DIRECT_PAIR']
 reciprocal=sum(x['reciprocal']=='2' for x in o)
 row=dict(species=sp,n=200,candidate=sum(bool(x.get('chrom')) for x in o),high=conf['HIGH'],high_ci=wilson(conf['HIGH'],200),moderate=conf['MODERATE'],ambiguous=conf['AMBIGUOUS'],unmapped=conf['UNRESOLVED'],reciprocal_resolved=reciprocal,conserved=states['INVERTED_PAIR_CONSERVED'],remodeled=states['INVERTED_PAIR_REMODELED'],direct=states['DIRECT_PAIR'],single_supported=0,multicopy=states['MULTICOPY_COMPLEX'],architecture_unresolved=states['UNRESOLVED'],paired=paired,inverted_all_ci=wilson(inv,200),inverted_resolved_ci=wilson(inv,reciprocal),inverted_paired_ci=wilson(inv,paired))
 for label,n in [('all',200),('resolved',reciprocal),('paired',paired)]:row['inverted_fraction_'+label]=inv/n if n else ''
 for k in ['target_spacer','spacer_ratio','spacer_difference','arm1_ratio','arm2_ratio','within_target_identity']:
  z=sorted(float(x[k]) for x in r if x['state'] in ['INVERTED_PAIR_CONSERVED','INVERTED_PAIR_REMODELED','DIRECT_PAIR'] and x[k])
  row[k+'_median']=statistics.median(z) if z else '';row[k+'_q25']=z[int(.25*(len(z)-1))] if z else '';row[k+'_q75']=z[int(.75*(len(z)-1))] if z else ''
 for f in ['1_5','3']:row['remodeled_fold_'+f]=sum(x['state'].startswith('INVERTED') and x.get('state_fold_'+f)=='INVERTED_PAIR_REMODELED' for x in r)
 out.append(row)
write(P/'results/architecture_summary.tsv',out)
