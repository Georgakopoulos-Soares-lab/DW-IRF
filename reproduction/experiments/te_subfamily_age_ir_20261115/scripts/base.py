"""Native CHM13 RepeatMasker joined records; exact unique-base masks."""
import csv,subprocess,re,gzip,os
from bisect import bisect_left
from itertools import accumulate
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parents[1];ROOT=P.parents[1]; O=P/'results'
G=ROOT/'experiments/ir_substrate_geometry_20260726'
DATA=Path(os.environ.get('DWIRF_DATA_DIR',ROOT/'data'))
SIZE=Path(os.environ.get('DWIRF_HS1_SIZES',ROOT/'experiments/reference/hs1.chrom.sizes.txt'))
ARM=Path(os.environ.get('DWIRF_HS1_ARM_UNION',ROOT/'experiments/paper_enrichment_analysis_20260909/results/t2t_chm13_ir_arms.ir_arms.merged.bed'))
CS=DATA/'t2t_hs1/annotations/chm13v2.0_censat_v2.0.bed'
def merge(v):
 out=[]
 for a,b in sorted(v):
  if out and a<=out[-1][1]:out[-1]=(out[-1][0],max(b,out[-1][1]))
  else:out.append((a,b))
 return out
def intersect(a,b):
 out=[];i=j=0
 while i<len(a) and j<len(b):
  x,y=a[i];z,w=b[j]
  if max(x,z)<min(y,w):out.append((max(x,z),min(y,w)))
  if y<w:i+=1
  else:j+=1
 return out
def complement(v,n):
 return [(a,b) for a,b in zip([0]+[b for a,b in v],[a for a,b in v]+[n]) if a<b]
def bp(v):return sum(b-a for a,b in v)
class Index:
 def __init__(self,iv):
  self.a=[a for a,b in iv];self.b=[b for a,b in iv];self.s=[0]+list(accumulate(b-a for a,b in iv))
 def prefix(self,x):
  i=bisect_left(self.a,x)
  return self.s[i]-(max(0,self.b[i-1]-x) if i else 0)
 def count(self,a,b):return self.prefix(b)-self.prefix(a)
def bed(path):
 d=defaultdict(list)
 for l in path.open():
  x=l.split()
  if len(x)>=3 and x[1].isdigit():d[x[0]].append((int(x[1]),int(x[2])))
 return {k:merge(v) for k,v in d.items()}
def classify(label,fam):
 if fam=='Alu' and re.match(r'^Alu[JSY]',label):return 'Alu'+label[3]
 return ''
def parse(line):
 x=line.rstrip('\n').split('\t');groups=defaultdict(list)
 for seg in x[13].strip().split(','):
  z=seg.split()
  if len(z)==16 and z[-1]=="*":z.pop()
  if len(z)!=15:raise ValueError((len(z),seg[:200]))
  if z[10] in ('LINE/L1','SINE/Alu'):groups[z[9],z[10],z[8],z[14]].append(z)
 for (lab,cl,strand,tid),segments in groups.items():
  arr=[];cons=[];d=0.;w=0;ct=[]
  for z in segments:
   assert x[0]==z[4]
   a,b=int(z[5])-1,int(z[6]);assert 0<=a<b and int(x[1])<=a<b<=int(x[2])
   u,v,g=(int(z[11])-1,int(z[12]),int(z[13].strip('()'))) if strand=='+' else (int(z[13])-1,int(z[12]),int(z[11].strip('()')))
   assert 0<=u<v
   arr.append((a,b));cons.append((u,v));ct.append(v+g);d+=(b-a)*float(z[1]);w+=b-a
  arr=merge(arr);cons=merge(cons)
  yield lab,cl.split('/')[1],arr,bp(cons)/max(ct),d/w,('+' if strand=='+' else '-'),tid
def main():
 sizes={k:int(v) for k,v in (l.split() for l in SIZE.open()) if re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)',k)}
 arms=bed(ARM);long=bed(O/'long_spacer_arm_union.bed');cen=bed(CS)
 assert sum(sizes.values())==3117275501 and sum(map(bp,arms.values()))==474577610
 allr=[];cells=defaultdict(lambda:[0,0.,0]); univ=[]; names=['chrom','subfamily','family','start','end','bp','consensus_fraction','divergence_pct','strand','rmsk_id','arm_bp','long_arm_bp','censat_bp','sd_bp','blocks']
 with gzip.open(O/'copy_inventory.tsv.gz','wt',compresslevel=3) as h:
  w=csv.writer(h,delimiter='\t');w.writerow(names)
  for c,n in sizes.items():
   sd=bed(G/f'annotations/sedef_by_chrom/{c}.sedef.blocks.bed').get(c,[])
   contexts={'all':[(0,n)],'non_censat':complement(cen.get(c,[]),n),'sd':sd,'non_sd':complement(sd,n)}
   masks={k:{'all_spacers':intersect(v,arms[c]),'gap_ge_10kb':intersect(v,long[c])} for k,v in contexts.items()}
   for k,v in contexts.items():
    for typ,mask in masks[k].items():univ.append(dict(chrom=c,context=k,spacer_set=typ,genome_bp=bp(v),arm_bp=bp(mask)))
   ix,il,ic,isd=map(Index,(arms[c],long[c],cen.get(c,[]),sd)); by=defaultdict(list)
   tool=G/'annotations/bigBedToBed.macOSX.arm64'
   proc=subprocess.Popen([str(tool),f'-chrom={c}',str(G/'annotations/chm13v2.0_rmsk.bb'),'stdout'],stdout=subprocess.PIPE,text=True)
   for line in proc.stdout:
    for r in parse(line):
     lab,fam,iv,cf,div,strand,tid=r;assert iv[-1][1]<=n and cf<=1
     size=bp(iv); a,l,ce,s=[sum(t.count(u,v) for u,v in iv) for t in (ix,il,ic,isd)]
     assert 0<=l<=a<=size
     by[lab,fam].extend(iv)
     w.writerow([c,lab,fam,iv[0][0],iv[-1][1],size,round(cf,7),round(div,5),strand,tid,a,l,ce,s,','.join(f'{u}:{v}' for u,v in iv)])
     # Marginal and shared-bin overlap-weighted summaries across contrasting clades.
     group=('recent_PA2_6' if lab=='L1HS' or lab in {f'L1PA{i}' for i in range(2,7)} else 'older_PA7_16' if lab in {f'L1PA{i}' for i in range(7,17)} else '') if fam=='L1' else classify(lab,fam)
     if group:
      lb=int(np.searchsorted([300,600,1000,2000,4000,4800],size,side='right'));db=int(div//5)
      key=(c,fam,group,lb,db,int(ce>0),int(s>0))
      z=cells[key];z[0]+=1;z[1]+=a/size;z[2]+=int(a>0)
   assert proc.wait()==0
   for (lab,fam),iv in by.items():
    iv=merge(iv)
    for k,v in contexts.items():
     sub=intersect(iv,v)
     for typ,mask in masks[k].items():allr.append(dict(chrom=c,subfamily=lab,family=fam,context=k,spacer_set=typ,annotation_bp=bp(sub),overlap_bp=bp(intersect(sub,mask))))
   print(c,len(by),flush=True)
 pd.DataFrame(allr).to_csv(O/'subfamily_by_chromosome.tsv',sep='\t',index=False)
 pd.DataFrame(univ).to_csv(O/'universe.tsv',sep='\t',index=False)
 pd.DataFrame([(*k,*v) for k,v in cells.items()],columns=['chrom','family','age_group','length_bin','div_bin','censat','sd','copies','sum_copy_fraction','overlap_copies']).to_csv(O/'adjustment_cells.tsv',sep='\t',index=False)
if __name__=='__main__':main()
