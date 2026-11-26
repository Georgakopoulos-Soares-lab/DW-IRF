"""Bounded copy validation; no whole-locus search or expansion to 200."""
from pilot import *
import json
out=P/'copy_validation';out.mkdir(exist_ok=True)
v=P/'validation/orthology_revision'
random=read(P/'results/selected_human_loci.tsv')[:15]
controls=[r for r in read(P/'config/controls.tsv') if r['locus'] in ('C034','C022','C187')]
loci={r['locus']:r for r in random+controls}; H=Human(); queries={}; origins={}
for id,r in loci.items():
 for side,coords in [('L',('ls','le')),('R',('rs','re'))]:
  a,b=[int(r[k]) for k in coords]
  for k in (2000,10000):
   for end,l,h in [('U',a-k,a),('D',b,b+k)]:
    q=f'{id}:{side}:{end}:{k}';l,h,seq=H.get(r['chrom'],l,h)
    if len(seq)>=500:queries[q]=seq;origins[q]=(r['chrom'],l,h)
with (out/'anchors.fa').open('wb') as f:
 for q,seq in queries.items():fa(f,q,seq)
ev=[]; pending=[]; maps={}; architecture={}; broad=defaultdict(list)
for line in (v/'candidate_chains.jsonl').open():
 z=json.loads(line)
 for g in z['alternatives']:
  a=g[0];u,d=a['up'],a['down'];broad[z['locus'],z['species']].append((u[0],min(u[1],d[1]),max(u[2],d[2])))
for name in ('controls','random'):
 for r in read(v/name/'split.orthology_mapping.tsv'):maps[r['locus'],r['species']]=r
 for r in read(v/name/'split.architecture_classifications.tsv'):architecture[r['locus'],r['species']]=r
with (out/'back.fa').open('wb') as back:
 for sp in species:
  f=out/f'{sp}.anchors.paf';align(old/sp/'genome.mmi',out/'anchors.fa',f);ah=paf(f)
  ref=TwoBit(next((root/'data/t2t_primates_primary'/sp).glob('*.2bit')))
  armhits={k:paf(P/'validation'/k/f'{sp}.paf') for k in ('original','controls')}
  for id,r in loci.items():
   b=maps[id,sp]
   for side in 'LR':
    key=id+side; hh=armhits['controls' if id.startswith('C') else 'original'][key]
    for hit in distinct([h for h in hh if h[4]>=.7 and h[5]>=.8]):
     c,a,z,strand,cov,ident,mq=hit
     contexts=[(cc,l,h) for cc,l,h in broad[id,sp] if c==cc and l-20000<=a<z<=h+20000]
     row=dict(locus=id,species=sp,arm=side,chrom=c,start=a,end=z,strand=strand,coverage=cov,identity=ident,mapq=mq,broad_candidates=len(contexts),reason='outside all retained broad placements' if not contexts else 'no independent local anchor pair')
     ev.append(row)
     for k in (2000,10000):
      qu,qd=[f'{id}:{side}:{t}:{k}' for t in 'UD']; cand=[]
      for q in (qu,qd):
       hs=distinct([h for h in ah[q] if h[4]>=.65 and h[5]>=.8]);cand.append(hs)
      for u,d in choose(*cand):
       if u[0]!=c or u[3]!=strand:continue
       l,h=(u[2],d[1]) if strand=='+' else (d[2],u[1])
       if not (l-500<=a and z<=h+500 and abs(a-l)<=2000 and abs(z-h)<=2000):continue
       j=len(pending); rr=dict(**row);rr.update(scale=k,up_start=u[1],up_end=u[2],down_start=d[1],down_end=d[2],forward_unique=all(len(v)==1 and v[0][6]>=30 for v in cand),anchor_id=j,reason='reciprocal pending');ev.append(rr)
       for t,x in zip('UD',(u,d)):fa(back,f'{j}{t}',ref.sequence_chunk(ref.metadata(c),x[1],x[2]))
       pending.append((rr,qu,qd))
align(S/'longest_ir_distribution_20261017/human.mmi',out/'back.fa',out/'back.paf'); hits=paf(out/'back.paf')
for rr,qu,qd in pending:
 passes=[]
 for t,q in zip('UD',(qu,qd)):
  c,a,b=origins[q]; hs=distinct([h for h in hits[str(rr['anchor_id'])+t] if h[4]>=.65 and h[5]>=.8])
  passes.append(len(hs)==1 and hs[0][0]==c and hs[0][3]==rr['strand'] and hs[0][6]>=30 and ov(a,b,hs[0][1],hs[0][2])>=.6*(b-a))
 rr['reciprocal']=sum(passes);rr['reason']='local support' if all(passes) and rr['forward_unique'] and rr['broad_candidates']==1 else 'ambiguous, out-of-context or nonreciprocal anchors'
write(out/'candidate_evidence.tsv',ev)
rows=[]
for (id,sp),a in architecture.items():
 if id not in loci or sp not in species:continue
 r=loci[id]; row=dict(locus=id,species=sp,old_state=a['state'],pair_homology=a.get('sequence_pair_state') or a['state'],broad_groups=len(broad[id,sp]),human_chrom=r['chrom'],human_ls=r['ls'],human_le=r['le'],human_rs=r['rs'],human_re=r['re'],human_full_spacer=int(r['rs'])-int(r['le']))
 for k in ('block1_start','block1_end','block2_start','block2_end','target_spacer','within_target_identity'):row[k]=a.get(k,'')
 copies=[]
 for side in 'LR':
  z={(x['chrom'],x['start'],x['end'],x['strand']) for x in ev if x['locus']==id and x['species']==sp and x['arm']==side and x['reason']=='local support'}
  row[side+'_copy_count']=len(z);copies.append(next(iter(z)) if len(z)==1 else None)
 row['both_copies']=bool(all(copies) and copies[0][0]==copies[1][0] and ov(*copies[0][1:3],*copies[1][1:3])==0)
 row['same_pair']=False
 if row['both_copies'] and a.get('block1_start') and a.get('within_target_identity'):
  s=sorted(copies,key=lambda h:h[1]);m=maps[id,sp]
  row['same_pair']=row['broad_groups']==1 and all(h[0]==m['chrom'] and ov(h[1],h[2],int(a[f'block{i}_start']),int(a[f'block{i}_end']))>=.8*max(h[2]-h[1],int(a[f'block{i}_end'])-int(a[f'block{i}_start'])) for i,h in enumerate(s,1))
 row['state']=('INVERTED_COPY_SUPPORTED' if row['pair_homology'].startswith('INVERTED') else row['pair_homology']) if row['same_pair'] else ('MULTICOPY_COMPLEX' if a['state']=='MULTICOPY_COMPLEX' else 'UNRESOLVED')
 rows.append(row)
write(out/'copy_classifications.tsv',rows)
