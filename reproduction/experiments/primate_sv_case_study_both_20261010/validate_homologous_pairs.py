#!/usr/bin/env python3
"""Validate orientations by aligning extracted homologous blocks to each other."""
import argparse,csv,itertools,subprocess,hashlib
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--exp',type=Path,required=True);p.add_argument('--scratch',type=Path,required=True);p.add_argument('--species',required=True);a=p.parse_args()
targets=set('C022 C184 C192 C193'.split());root=a.exp.parents[1]
rows=list(csv.DictReader(open(a.exp/f'{a.species}.locus_arm_hits.tsv'),delimiter='\t'))
outdir=a.scratch/a.species/'pair_validation';outdir.mkdir(parents=True,exist_ok=True)
mm=a.scratch/'tools/minimap2/minimap2';out=[]
def extract(chrom,s,e):
 path=root/f'data/t2t_primates_primary/{a.species}/chromosomes/{chrom}.fa'
 with open(path,'rb') as f:
  f.readline();off=f.tell();line=f.readline();bw=len(line.rstrip(b'\r\n'));lw=len(line)
  lo=off+s//bw*lw+s%bw;hi=off+(e-1)//bw*lw+(e-1)%bw+1;f.seek(lo)
  seq=f.read(hi-lo).replace(b'\r',b'').replace(b'\n',b'').decode().upper();assert len(seq)==e-s
 return seq
for cid in sorted(targets):
 candidates=[r for r in rows if r['candidate_id']==cid and r['query']==cid+'_L' and float(r['qfrac'])>=.6 and float(r['identity'])>=.8 and int(r['te'])-int(r['ts'])<=2*int(r['qlen'])]
 candidates.sort(key=lambda r:-int(r['matches']));blocks=[]
 for h in candidates:
  if any(h['chrom']==v['chrom'] and max(0,min(int(h['te']),int(v['te']))-max(int(h['ts']),int(v['ts'])))>=.5*min(int(h['te'])-int(h['ts']),int(v['te'])-int(v['ts'])) for v in blocks):continue
  blocks.append(h)
  if len(blocks)==4:break
 for i,(x,y) in enumerate(itertools.combinations(blocks,2),1):
  if x['chrom']!=y['chrom'] or max(int(x['ts']),int(y['ts']))<min(int(x['te']),int(y['te'])):continue
  x,y=sorted([x,y],key=lambda r:int(r['ts']));seqs=[];fas=[]
  for side,h in enumerate([x,y]):
   seq=extract(h['chrom'],int(h['ts']),int(h['te']));seqs.append(seq)
   fa=outdir/f'{cid}.{i}.{side}.fa';fa.write_text(f'>{cid}_{side}\n'+seq+'\n');fas.append(fa)
  record=dict(species=a.species,candidate_id=cid,chrom=x['chrom'],block1_start=int(x['ts']),block1_end=int(x['te']),block2_start=int(y['ts']),block2_end=int(y['te']),human_arm_qfrac1=x['qfrac'],human_arm_qfrac2=y['qfrac'],human_arm_orientation_inference='direct' if x['strand']==y['strand'] else 'inverted',validation_status='no_comparable_alignment',validated_orientation='',identity_pct='',query_aligned_fraction='',target_aligned_fraction='',block1_sha256=hashlib.sha256(seqs[0].encode()).hexdigest(),block2_sha256=hashlib.sha256(seqs[1].encode()).hexdigest(),block1_n_fraction=seqs[0].count('N')/len(seqs[0]),block2_n_fraction=seqs[1].count('N')/len(seqs[1]))
  paf=outdir/f'{cid}.{i}.paf'
  with open(paf,'w') as f,open(outdir/f'{cid}.{i}.log','w') as log:
   try:subprocess.run([str(mm),'-xasm20','-c','--secondary=no','-t2',str(fas[0]),str(fas[1])],stdout=f,stderr=log,timeout=10,check=True)
   except subprocess.TimeoutExpired:record['validation_status']='timeout_unresolved';out.append(record);continue
  alignments=[line.rstrip().split('\t') for line in paf.read_text().splitlines()]
  if alignments:
   best=max(alignments,key=lambda f:int(f[9]));identity=int(best[9])/int(best[10]);qfrac=(int(best[3])-int(best[2]))/int(best[1]);tfrac=(int(best[8])-int(best[7]))/int(best[6])
   record.update(validated_orientation='direct' if best[4]=='+' else 'inverted',identity_pct=100*identity,query_aligned_fraction=qfrac,target_aligned_fraction=tfrac)
   if identity>=.8 and min(qfrac,tfrac)>=.6:
    record['validation_status']='validated'
    assert record['validated_orientation']==record['human_arm_orientation_inference']
  out.append(record)
if out:
 with open(a.exp/f'{a.species}.homologous_pair_validation.tsv','w') as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t');w.writeheader();w.writerows(out)
print(a.species,'pairs',len(out),'validated',sum(r['validation_status']=='validated' for r in out))
