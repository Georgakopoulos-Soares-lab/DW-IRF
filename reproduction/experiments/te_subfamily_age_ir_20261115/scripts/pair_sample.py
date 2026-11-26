import gzip,csv,re,random
from collections import defaultdict,Counter
import pandas as pd
from base import G,O
rng=random.Random(20261115); counts=Counter();picked=defaultdict(list);stats=defaultdict(lambda:[0,0,0.,0.,0.,0])
def group(l,f):
 if f=='LINE/L1' and (l=='L1HS' or re.fullmatch(r'L1PA(?:[2-9]|1[0-6])',l)):return l
 if f=='SINE/Alu' and re.match('Alu[JSY]',l):return l[:4]
 return ''
for p in sorted((G/'results/loci_80/representatives_by_chrom').glob('*.tsv.gz')):
 with gzip.open(p,'rt') as f:
  keys=next(f).rstrip('\n').split('\t'); ix={k:i for i,k in enumerate(keys)}
  for line in f:
   z=line.rstrip('\n').split('\t'); lab=z[ix['best_shared_te_subfamily']];fam=z[ix['best_shared_te_family']];g=group(lab,fam)
   if not g:continue
   gap=int(z[ix['spacer_len']]);x=float(z[ix['best_shared_te_subfamily_fraction']]);identity=float(z[ix['identity']]); ori=z[ix['opposite_orientation_te_pair']]=='True'
   for t in (.25,.5,.75):
    if x<t:continue
    for block in ['all']+(['gap_ge_10kb'] if gap>=10000 else []):
     a=stats[lab,fam,block,t];a[0]+=1;a[1]+=ori;a[2]+=identity;a[3]+=gap;a[4]+=float(z[ix['mean_arm_len']]);a[5]+=z[ix['inverted_segdup_supported']]=='True'
   if x<.5 or gap<10000 or z[ix['primary_class_t50']]!='Same-subfamily TE-dominated':continue
   r=picked[g];counts[g]+=1
   j=len(r) if len(r)<32 else rng.randrange(counts[g])
   if j>=32:continue
   row={k:z[ix[k]] for k in ['ir_id','chrom','left_start','left_end','right_start','right_end','identity','spacer_len','best_shared_te_subfamily','best_shared_te_subfamily_fraction','inverted_segdup_supported']}
   row.update(group=g)
   if j==len(r):r.append(row)
   else:r[j]=row
 print(p.name,flush=True)
pd.DataFrame([dict(subfamily=k[0],family=k[1],spacer_set=k[2],both_arm_minimum=k[3],n_loci=v[0],orientation_tag_n=v[1],mean_ir_identity=v[2]/v[0],mean_spacer=v[3]/v[0],mean_arm_length=v[4]/v[0],inverted_sd_tag_n=v[5]) for k,v in stats.items()]).to_csv(O/'paired_te_ir_results.tsv',sep='\t',index=False)
out=[dict(r,sampling_stratum_N=counts[g],inclusion_probability=len(rr)/counts[g]) for g,rr in sorted(picked.items()) for r in rr]
pd.DataFrame(out).to_csv(O/'pair_alignment_sample.tsv',sep='\t',index=False)
