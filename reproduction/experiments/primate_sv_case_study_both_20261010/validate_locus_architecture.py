#!/usr/bin/env python3
"""Targeted sequence validation of duplication orientation; never runs IRF."""
import argparse,csv,subprocess,json,math
from pathlib import Path
from collections import defaultdict
p=argparse.ArgumentParser();p.add_argument('--exp',type=Path,required=True);p.add_argument('--scratch',type=Path,required=True);p.add_argument('--species',required=True);p.add_argument('--targets',type=Path,required=True);p.add_argument('--timeout',type=int,default=30);p.add_argument('--output-label',default='');a=p.parse_args()
read=lambda f:list(csv.DictReader(open(f),delimiter='\t'))
human={r['ir_id']:r for r in read(a.exp/'human_all_paired_ir_loci.tsv')};windows=read(a.exp/f'{a.species}.orthology_windows.tsv');hits=defaultdict(list)
for r in read(a.exp/f'{a.species}.locus_arm_hits.tsv'):hits[r['candidate_id']].append(r)
outdir=a.scratch/a.species/'loci';outdir.mkdir(parents=True,exist_ok=True)
root=a.exp.parents[1]; mm=a.scratch/'tools/minimap2/minimap2'
def extract(path,start,end):
 with open(path,'rb') as h:
  header=h.readline();assert header.startswith(b'>');off=h.tell();line=h.readline();bw=len(line.rstrip(b'\r\n'));lw=len(line)
  left=off+start//bw*lw+start%bw;right=off+(end-1)//bw*lw+(end-1)%bw+1;h.seek(left);seq=h.read(right-left).replace(b'\n',b'').replace(b'\r',b'').decode().upper();assert len(seq)==end-start
  return seq
rows=[];quality=[]
selected=set(a.targets.read_text().split())
for w in windows:
 h=human[w['ir_id']]
 cid=w['candidate_id']
 if cid not in selected:continue
 if w['orthology_status']=='unresolved':
  quality.append(dict(species=a.species,candidate_id=cid,ir_id=h['ir_id'],chrom='',start='',end='',length='',n_fraction='',validation_status='unresolved_orthology'));continue
 start=int(w['window_start']);end=int(w['window_end'])
 if end-start>3000000:
  quality.append(dict(species=a.species,candidate_id=cid,ir_id=h['ir_id'],chrom=w['chrom'],start=start,end=end,length=end-start,n_fraction='',validation_status='skipped_window_over_3Mb'));continue
 source=root/f'data/t2t_primates_primary/{a.species}/chromosomes/{w["chrom"]}.fa';seq=extract(source,start,end);fa=outdir/f'{cid}.fa'
 with open(fa,'w') as f:
  f.write('>'+cid+'\n')
  for j in range(0,len(seq),80):f.write(seq[j:j+80]+'\n')
 quality.append(dict(species=a.species,candidate_id=cid,ir_id=h['ir_id'],chrom=w['chrom'],start=start,end=end,length=len(seq),n_fraction=seq.count('N')/len(seq),validation_status='completed'))
 paf=outdir/f'{cid}.self.paf'
 with open(paf,'w') as f,open(outdir/f'{cid}.self.log','w') as err:
  try:
   subprocess.run([str(mm),'-x','asm20','-k15','-w5','-DP','--dual=no','-c','--cs=short','-t2',str(fa),str(fa)],stdout=f,stderr=err,check=True,timeout=a.timeout)
  except subprocess.TimeoutExpired:
   quality[-1]['validation_status']='timeout_unresolved';print(cid,'validation timeout; architecture unresolved',flush=True);continue
 candidates=[];seen=set()
 for line in open(paf):
  x=line.rstrip().split('\t');qs,qe,ts,te=[int(x[i]) for i in [2,3,7,8]]
  if max(qs,ts)<min(qe,te):continue
  l,L,r,R=(qs,qe,ts,te) if qs<ts else (ts,te,qs,qe)
  key=l,L,r,R,x[4]
  if key in seen:continue
  seen.add(key);mn=min(L-l,R-r)
  if mn<1000:continue
  identity=int(x[9])/int(x[10])
  if identity<.8:continue
  support=[]
  for s,e in [(l+start,L+start),(r+start,R+start)]:
   support.append(max([min(1,max(0,min(e,int(v['te']))-max(s,int(v['ts'])))/min(e-s,int(v['qlen']))) for v in hits[cid]]+[0]))
  score=(int(min(support)>=.25),min(support)*min(2,math.sqrt(mn/int(h['min_arm_len']))),mn,identity)
  d=dict(species=a.species,candidate_id=cid,human_ir_id=h['ir_id'],chrom=w['chrom'],left_start_0based=l+start,left_end_0based=L+start,right_start_0based=r+start,right_end_0based=R+start,arm_len_left=L-l,arm_len_right=R-r,spacer_len=r-L,identity_pct=100*identity,orientation='inverted' if x[4]=='-' else 'direct',human_arm_support_L=support[0],human_arm_support_R=support[1],arm_supported=min(support)>=.25,rank_score=score[1])
  candidates.append((score,d))
 for ori in ['direct','inverted']:
  for rank,(_,d) in enumerate(sorted((v for v in candidates if v[1]['orientation']==ori),key=lambda v:v[0],reverse=True)[:20],1):d['rank_within_orientation']=rank;rows.append(d)
 print(cid,'selfalign_pairs',len(candidates),flush=True)
for name,data in [(f'{a.species}{a.output_label}.sequence_validation.tsv',rows),(f'{a.species}{a.output_label}.sequence_quality.tsv',quality)]:
 if data:
  with open(a.exp/name,'w') as f:
   out=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');out.writeheader();out.writerows(data)
print(json.dumps(dict(species=a.species,validated_windows=len(quality),retained_pairs=len(rows))))
