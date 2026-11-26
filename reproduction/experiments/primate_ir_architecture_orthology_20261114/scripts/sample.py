import csv, random, sys
from collections import Counter
from pathlib import Path
def select(path,seed=20261114,n=200):
 rng=random.Random(seed); sample=[]; sizes=Counter()
 with open(path) as f:
  rows=csv.DictReader(f,delimiter='\t')
  for i,r in enumerate(rows,1):
   sizes[int(r['n_calls'])]+=1
   if i<=n:sample.append(r)
   else:
    j=rng.randrange(i)
    if j<n:sample[j]=r
 return sample,sizes
if __name__=='__main__':
 out=Path(sys.argv[1]); summary=[]
 for t,path in zip([.8,.7,.9],sys.argv[2:]):
  rows,sizes=select(path); total=sum(sizes.values())
  summary.append(dict(threshold=t,eligible_calls=sum(k*v for k,v in sizes.items()),groups=total,singletons=sizes[1],largest=max(sizes)))
  with (out/f'group_sizes_{t}.tsv').open('w') as f:
   f.write('calls_per_group\tgroups\n')
   for k,v in sorted(sizes.items()):f.write(f'{k}\t{v}\n')
  if t==.8:
   assert len(rows)==200
   for i,r in enumerate(rows,1):r.update(locus=f'P{i:03d}',inclusion_probability=200/total,seed=20261114)
   with (out/'selected_human_loci.tsv').open('w') as f:
    w=csv.DictWriter(f,rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
 with (out/'sampling_frame_summary.tsv').open('w') as f:
  w=csv.DictWriter(f,summary[0],delimiter='\t');w.writeheader();w.writerows(summary)
