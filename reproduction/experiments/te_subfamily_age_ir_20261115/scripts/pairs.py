"""Geometry-only opportunity counts plus sampled direct sequence validation."""
import bisect,collections,csv,gzip,hashlib,random,re,subprocess,tempfile
from pathlib import Path
import pandas as pd
from base import O,ROOT,bp
rng=random.Random(20261115)
def tsv(path):
 with (gzip.open(path,'rt') if str(path).endswith('.gz') else open(path)) as f:yield from csv.DictReader(f,delimiter='\t')
def age(l):return l=='L1HS' or bool(re.fullmatch(r'L1PA(?:[2-9]|1[0-6])',l))
def clip(blocks,a,b):return [(max(l,a),min(r,b)) for l,r in blocks if max(l,a)<min(r,b)]
samples=list(tsv(O/'pair_alignment_sample.tsv')); inv_by=collections.defaultdict(list); requested=collections.defaultdict(list)
for r in samples:
 r['ls']=int(r['left_start'])-1;r['le']=int(r['left_end']);r['rs']=int(r['right_start'])-1;r['re']=int(r['right_end'])
 assert r['rs']-r['le']==int(r['spacer_len'])
 requested[r['chrom'],r['best_shared_te_subfamily']].append(r)
op=collections.defaultdict(list)
for r in tsv(O/'copy_inventory.tsv.gz'):
 key=r['chrom'],r['subfamily']
 if key not in requested and not (r['family']=='L1' and age(r['subfamily'])):continue
 blocks=[tuple(map(int,x.split(':'))) for x in r['blocks'].split(',')]
 a,b=int(r['start']),int(r['end']); row=(a,b,r['strand'],blocks,r['rmsk_id'])
 if key in requested:inv_by[key].append(row)
 if r['family']=='L1' and age(r['subfamily']) and max(y-x for x,y in blocks)>=1000 and r['strand'] in '+-':op[key].append(row)
valid=[];oprows=[];pool=collections.defaultdict(list)
def longest(blocks):return max(blocks,key=lambda q:q[1]-q[0])
for r in samples:
 if r['group'].startswith('Alu'):
  r.update(result='not tested: individual Alu is below long-arm threshold');valid.append(r);continue
 a,b,c,d=(r[k] for k in ['ls','le','rs','re']); candidates=[]
 for v in inv_by[r['chrom'],r['best_shared_te_subfamily']]:
  if v[0]>=d or v[1]<=a:continue
  l=clip(v[3],a,b);rr=clip(v[3],c,d)
  if l or rr:candidates.append((v,l,rr))
 L=[(v,l) for v,l,_ in candidates if bp(l)>=.5*(b-a)]
 R=[(v,z) for v,_,z in candidates if bp(z)>=.5*(d-c)]
 pairs=[(v,l,w,z) for v,l in L for w,z in R if v!=w and v[2]!=w[2] and max(y-x for x,y in l)>=1000 and max(y-x for x,y in z)>=1000]
 r.update(n_opposite_copy_assignments=len(pairs),n_L=len(L),n_R=len(R))
 if len(pairs)!=1:
  r.update(result='no qualifying contiguous opposed annotations' if not pairs else 'ambiguous multiple assignments');valid.append(r);continue
 v,l,w,z=pairs[0];x,y=longest(l),longest(z)
 r.update(copy1_id=v[4],copy2_id=w[4],copy1_strand=v[2],copy2_strand=w[2],copy1_annotated_fraction=bp(l)/bp(v[3]),copy2_annotated_fraction=bp(z)/bp(w[3]))
 pool[r['chrom']].append((r,x,y,'-'));valid.append(r)
# Count same-label disjoint >=10-kb-gap pairs without enumerating combinations.
# Each left copy indexes a suffix of allowable right copies; sample uniform integer ranks.
frames=collections.defaultdict(list)
for (chrom,label),data in op.items():
 by={s:sorted([r for r in data if r[2]==s]) for s in '+-'}
 starts={s:[r[0] for r in by[s]] for s in '+-'}
 for orient in ('inverted','direct'):
  total=0; choices=[]
  for s in '+-':
   t=s if orient=='direct' else ('-' if s=='+' else '+')
   for v in by[s]:
    j=bisect.bisect_left(starts[t],v[1]+10000); n=len(by[t])-j
    if n:choices.append((total,total+n,v,by[t],j));total+=n
  oprows.append(dict(chrom=chrom,subfamily=label,orientation=orient,geometry_opportunities=total,n_eligible_copy_records=len(data)))
  if total:frames[label,orient].append((chrom,total,choices))
opseq=[]
for (lab,ori),f in sorted(frames.items()):
 total=sum(n for _,n,_ in f);sample=rng.sample(range(total),min(32,total))
 for draw in sample:
  k=draw
  for chrom,n,choices in f:
   if k<n:break
   k-=n
  j=bisect.bisect_right(choices,k,key=lambda v:v[0])-1
  begin,end,v,rs,off=choices[j];assert begin<=k<end
  w=rs[off+k-begin]
  r=dict(chrom=chrom,subfamily=lab,orientation=ori,full_frame_N=total,inclusion_probability=len(sample)/total,copy1_id=v[4],copy2_id=w[4],gap=w[0]-v[1]);opseq.append(r)
  pool[chrom].append((r,longest(v[3]),longest(w[3]),'-' if ori=='inverted' else '+'))
def align(fa,q,seq,r,x,y,strand):
 xx=seq[x[0]:x[1]];yy=seq[y[0]:y[1]]
 assert len(xx)==x[1]-x[0] and len(yy)==y[1]-y[0]
 r.update(seq1_start=x[0],seq1_end=x[1],seq2_start=y[0],seq2_end=y[1],seq1_sha256=hashlib.sha256(xx).hexdigest(),seq2_sha256=hashlib.sha256(yy).hexdigest())
 fa.write_bytes(b'>a\n'+xx+b'\n');q.write_bytes(b'>b\n'+yy+b'\n')
 ret=subprocess.run(['minimap2','-t1','-xasm20','-k13','-w5','-c',str(fa),str(q)],check=True,capture_output=True,text=True)
 r['paf']=ret.stdout.strip().replace('\n','|').replace('\t',' ')
 hits=[]
 for line in ret.stdout.splitlines():
  z=line.split('\t');al=min(int(z[3])-int(z[2]),int(z[8])-int(z[7]));ident=int(z[9])/int(z[10])
  if z[4]==strand and al>=1000 and ident>=.8:
   hits.append((al,ident,al/(x[1]-x[0]),al/(y[1]-y[0])))
 r['result']='supported' if hits else 'no qualifying contiguous alignment'
 if hits:r['aligned_min_bp'],r['sequence_identity'],r['aligned_fraction1'],r['aligned_fraction2']=max(hits)
with tempfile.TemporaryDirectory() as tmp,gzip.open(ROOT/'data/t2t_hs1/hs1.fa.gz','rb') as f:
 seq=bytearray();name=None
 def flush():
  if name in pool:
   for r,x,y,s in pool[name]:align(Path(tmp)/'a.fa',Path(tmp)/'b.fa',seq,r,x,y,s)
   print(name,len(pool[name]),flush=True)
 for line in f:
  if line.startswith(b'>'):
   flush();name=line[1:].split()[0].decode();seq=bytearray()
  elif name in pool:seq.extend(line.strip().upper())
 flush()
assert all('result' in r for r in valid+opseq)
for rows,name in [(valid,'sequence_validated_pair_sample'),(opseq,'opportunity_sequence_sample'),(oprows,'pair_opportunity_results')]:
 pd.DataFrame(rows).to_csv(O/f'{name}.tsv.gz' if name!='pair_opportunity_results' else O/f'{name}.tsv',sep='\t',index=False,na_rep='NA')
