import csv,sys,os,subprocess,itertools,re
from pathlib import Path
from collections import defaultdict
from twobit_extract import TwoBit
from split_flanks import inventory,load,bounds
P=Path(__file__).resolve().parents[1]; W=Path(os.environ['WORK']); S=Path(os.environ['SCRATCH'])
root=W/'repeat_finder'; old=S/'primate_sv_case_study_20261010'; mm=old/'tools/minimap2/minimap2'
species='chimpanzee bonobo gorilla sumatran_orangutan bornean_orangutan siamang'.split()
def read(p):
 with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,rows):
 with open(p,'w') as f:
  fields=list(dict.fromkeys(k for r in rows for k in r));w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows)
def fa(f,name,seq):f.write(b'>'+name.encode()+b'\n'+seq+b'\n')
class Human:
 def __init__(self):self.h={}
 def get(self,c,a,b):
  if c not in self.h:
   f=(root/f'data/t2t_hs1/chromosomes/{c}.hs1.fa').open('rb');assert f.readline().split()[0]==b'>'+c.encode();off=f.tell();line=f.readline();bw=len(line.strip());lw=len(line)
   n,rem=divmod(os.fstat(f.fileno()).st_size-off,lw);self.h[c]=(f,off,bw,lw,n*bw+max(0,rem-(lw-bw)))
  f,off,bw,lw,n=self.h[c];a=max(a,0);b=min(b,n)
  if b<=a:return a,b,b''
  lo=off+a//bw*lw+a%bw;z=b-1; f.seek(lo);seq=f.read(off+z//bw*lw+z%bw+1-lo).replace(b'\n',b'').replace(b'\r',b'').upper();assert len(seq)==b-a;return a,b,seq
def align(index,q,out,threads=8):
 with open(out,'w') as f:subprocess.run([str(mm),'-t',str(threads),'-xasm20','-c','-N30','-p0.5',str(index),str(q)],stdout=f,check=True)
def paf(p):
 d=defaultdict(list)
 for line in open(p):
  f=line.rstrip().split('\t'); n,a,b,c=map(int,[f[1],f[2],f[3],f[10]])
  if c:d[f[0]].append((f[5],int(f[7]),int(f[8]),f[4],(b-a)/n,int(f[9])/c,int(f[11])))
 return d
def ov(a,b,c,d):return max(0,min(b,d)-max(a,c))
def distinct(hits):
 keep=[]
 for x in sorted(hits,key=lambda h:(h[4]*h[5],h[6]),reverse=True):
  if not any(x[0]==y[0] and ov(x[1],x[2],y[1],y[2])>=.8*min(x[2]-x[1],y[2]-y[1]) for y in keep):keep.append(x)
 return keep
def choose(left,right):
 pairs=[(a,b) for a,b in itertools.product(left,right) if a[0]==b[0] and a[3]==b[3] and (a[2]<=b[1] if a[3]=='+' else b[2]<=a[1])]
 return pairs
def label(a,b,hs,hl,hr,fold):
 gap=b[1]-a[2]
 if gap<0:return 'UNRESOLVED'
 if a[3]==b[3]:return 'DIRECT_PAIR'
 remodel=(abs(gap-hs)>=10000 and (gap/hs>fold or gap/hs<1/fold)) or any(not 1/fold<=x<=fold for x in ((a[2]-a[1])/hl,(b[2]-b[1])/hr))
 return 'INVERTED_PAIR_REMODELED' if remodel else 'INVERTED_PAIR_CONSERVED'
def main():
 n=int(sys.argv[1]); assert n in (5,15); mode=os.getenv('ORTH_MODE','independent'); out=P/(('orth_controls' if n==5 else 'orth_validation') if mode=='split' else ('debug_controls' if n==5 else 'debug_validation'));out.mkdir(exist_ok=True)
 sample=read(P/('config/controls.tsv' if n==5 else 'results/selected_human_loci.tsv'))[:n]; H=Human(); q=out/'queries.fa'; origin={}
 with q.open('wb') as f:
  for r in sample:
   ls,le,rs,re=map(lambda k:int(r[k]),('ls','le','rs','re'));id=r['locus'];c=r['chrom']
   for tag,a,b in [('L',ls,le),('R',rs,re)]+[(tag+str(k),a,b) for k in (10000,50000) for tag,a,b in [('U',ls-k,ls),('D',re,re+k)]]:
    a,b,seq=H.get(c,a,b)
    if seq:fa(f,id+tag,seq);origin[id+tag]=(c,a,b)
 pending=[];maps=[]
 reverse=out/'reciprocal.fa';rf=reverse.open('wb')
 for sp in species+(['human'] if n==5 else []):
  hits_path=out/f'{sp}.paf'; idx=S/'longest_ir_distribution_20261017/human.mmi' if sp=='human' else old/sp/'genome.mmi'
  if n==15:hits_path=P/'validation'/f'{sp}.paf'
  elif mode=='split':hits_path=P/'debug_controls'/f'{sp}.paf'
  elif not hits_path.exists():align(idx,q,hits_path)
  hits=paf(hits_path); fragments=load(hits_path) if mode=='split' else None
  ref=None if sp=='human' else TwoBit(next((root/'data/t2t_primates_primary'/sp).glob('*.2bit')))
  for r in sample:
   id=r['locus']; ls,le,rs,re=map(lambda k:int(r[k]),('ls','le','rs','re'))
   m=dict(locus=id,species=sp,confidence='UNRESOLVED',candidate_pairs=0,reciprocal=0);x=dict(locus=id,species=sp,human_spacer=rs-le,copies='',state='UNRESOLVED',reason='no collinear flank pair',native='not assessed')
   maps.append(m); pending.append((r,m,x))
   candidates=[]
   if mode=='split':
    groups,weak,overflow=inventory(fragments,id)
    m['placement_groups']=len(groups)
    if overflow or len(groups)>1:
     m['confidence']='AMBIGUOUS';x['reason']='competing flank placements';continue
    if not groups:continue
    g=groups[0][0];k=g['scale']
    def hit(chain,cov):
     return (*bounds(chain),cov,sum(z.matches for z in chain)/sum(z.columns for z in chain),min(z.mapq for z in chain))
    u=hit(g['up_chain'],g['up_coverage']);v=hit(g['down_chain'],g['down_coverage'])
    candidates=[(k,[u],[v],[(u,v)])]
    m['split_forward']=max(len(g['up_chain']),len(g['down_chain']))>1
   for k in (() if mode=='split' else (10000,50000)):
    l,d=[distinct([h for h in hits[id+t+str(k)] if h[4]>=.65 and h[5]>=.8]) for t in 'UD']
    pairs=choose(l,d)
    if pairs:candidates.append((k,l,d,pairs))
   if not candidates:continue
   k,l,d,pairs=min(candidates,key=lambda c:(len(c[3]),len(c[1])+len(c[2]),c[0]))
   m.update(candidate_pairs=len(pairs),up_hits=len(l),down_hits=len(d),flank_bp=k)
   if len(pairs)!=1:
    m['confidence']='AMBIGUOUS';x['reason']='multiple collinear flank pairs';continue
   a,b=pairs[0];c=a[0];lo,hi=(a[2],b[1]) if a[3]=='+' else (b[2],a[1])
   m.update(confidence='MODERATE',chrom=c,start=lo,end=hi,strand=a[3],up_mapq=a[6],down_mapq=b[6],up_identity=a[5],down_identity=b[5])
   conflict=any(len(ps)==1 and (ps[0][0][0]!=c or ps[0][0][3]!=a[3] or any(ov(u[1],u[2],v[1],v[2])==0 for u,v in zip(ps[0],(a,b)))) for _,_,_,ps in candidates)
   if conflict:
    m['confidence']='AMBIGUOUS';x['reason']='conflicting flank scales';continue
   m['strong_forward']=len(l)==len(d)==1 and min(a[6],b[6])>=30 and not conflict
   meta=ref.metadata(c) if ref else None
   extract=lambda a,b:ref.sequence_chunk(meta,a,b) if ref else H.get(c,a,b)[2]
   lo2,hi2=(lo,hi) if mode=='original' else (max(0,lo-20000),hi+20000)
   for t,h in zip('UD',(a,b)):fa(rf,sp+':'+id+t,extract(h[1],h[2]))
   raw={t:[h for h in hits[id+t] if h[0]==c and lo2<=h[1]<h[2]<=hi2 and h[4]>=.7 and h[5]>=.8] for t in 'LR'}
   x.update(left_hits=len(raw['L']),right_hits=len(raw['R']))
   blocks=sorted(distinct(raw['L']+raw['R']),key=lambda h:h[1]);x.update(copies=len(blocks),reason='fewer than two qualifying blocks')
   if len(blocks)>2:x.update(state='MULTICOPY_COMPLEX',reason='more than two distinct qualifying blocks');continue
   if len(blocks)!=2:continue
   a,b=blocks
   # A shared query phase determines pair orientation without relying on best-copy assignment.
   pairhits={}
   for t,hh in raw.items():
    first=[h for h in hh if ov(a[1],a[2],h[1],h[2])>=.8*min(a[2]-a[1],h[2]-h[1])]
    second=[h for h in hh if ov(b[1],b[2],h[1],h[2])>=.8*min(b[2]-b[1],h[2]-h[1])]
    if first and second:pairhits[t]=(first[0],second[0])
   x['shared_query']=bool(pairhits)
   if mode!='original':
    def supports(block,hh):
     return [h for h in hh if ov(block[1],block[2],h[1],h[2])>=.8*min(block[2]-block[1],h[2]-h[1])]
    assignments=[(u,v) for l,r in [(a,b),(b,a)] for u in supports(l,raw['L']) for v in supports(r,raw['R']) if ov(u[1],u[2],v[1],v[2])==0]
    if not assignments or b[1]<a[2]:
     x['reason']='no distinct independently supported L/R copies';continue
    u,v=max(assignments,key=lambda p:sum(h[4]*h[5] for h in p))
    u,v=sorted((u,v),key=lambda h:h[1])
   else:
    if not pairhits or len(set(u[3]==v[3] for u,v in pairhits.values()))!=1 or b[1]<a[2]:
     x['reason']='no shared consistent two-copy alignment';continue
    u,v=next(iter(pairhits.values()))
   hl,hr=(le-ls,re-rs) if m['strand']=='+' else (re-rs,le-ls)
   x.update(block1_start=a[1],block1_end=a[2],block2_start=b[1],block2_end=b[2],target_spacer=b[1]-a[2],spacer_ratio=(b[1]-a[2])/(rs-le),arm1_ratio=(a[2]-a[1])/hl,arm2_ratio=(b[2]-b[1])/hr,query1_coverage=u[4],query2_coverage=v[4],human_target_identity1=u[5],human_target_identity2=v[5])
   # Pairwise sequence validation; both sequence coverage fractions are required.
   tfa=out/'pair_target.fa';sfa=out/'pair_query.fa'
   with tfa.open('wb') as f:fa(f,'a',extract(a[1],a[2]))
   with sfa.open('wb') as f:fa(f,'b',extract(b[1],b[2]))
   proc=subprocess.run([str(mm),'-t1','-xasm20','-c',str(tfa),str(sfa)],capture_output=True,text=True,check=True)
   with (out/f'{sp}.{mode}.pair_evidence.txt').open('a') as f:f.write(id+'\n'+proc.stdout)
   ok=[]
   for line in proc.stdout.splitlines():
    z=line.split('\t');qc=(int(z[3])-int(z[2]))/int(z[1]);tc=(int(z[8])-int(z[7]))/int(z[6])
    if min(qc,tc)>=.65 and int(z[9])/int(z[10])>=.8 and (mode!='original' or (z[4]=='-')==(u[3]!=v[3])):ok.append((int(z[9])/int(z[10]),qc,tc,z[4]))
   if not ok or len({k[3] for k in ok})!=1:x.update(state='UNRESOLVED',reason='target pair lacks concordant full-block alignment');continue
   ident,qc,tc,strand=max(ok,key=lambda z:min(z[1:3]));u=(*a[:3],'+',*a[4:]);v=(*b[:3],strand,*b[4:]);x.update(state=label(u,v,rs-le,hl,hr,2),orientation='inverted' if strand=='-' else 'direct',within_target_identity=ident,pair_query_coverage=qc,pair_target_coverage=tc,reason='target pair sequence alignment supports orientation')
   x['state_fold_1_5']=label(u,v,rs-le,hl,hr,1.5)
   x['state_fold_3']=label(u,v,rs-le,hl,hr,3)
 rf.close(); backpath=out/'reciprocal.paf'
 if n==15 and mode!='split':backpath=P/'validation/reciprocal.paf'
 elif not backpath.exists():align(S/'longest_ir_distribution_20261017/human.mmi',reverse,backpath)
 back=paf(backpath); back_frag=load(backpath) if mode=='split' else None
 for r,m,x in pending:
  x['orthology_confidence']=m['confidence']
  if m['confidence']!='MODERATE':continue
  sp=m['species'];id=r['locus'];k=m['flank_bp']; passes=[]
  for t in 'UD':
   c,a,b=origin[id+t+str(k)]
   hs=distinct([h for h in back[sp+':'+id+t] if h[4]>=.65 and h[5]>=.8])
   if mode=='split' and m.get('split_forward'):
    from split_flanks import placements,overlap
    ps,overflow=placements(back_frag[sp+':'+id+t]);groups=[]
    for chain,cov in sorted(ps,key=lambda v:v[1],reverse=True):
     z=bounds(chain)
     if not any(overlap(z,y[0]) for y in groups):groups.append((z,chain))
    passes.append(not overflow and len(groups)==1 and groups[0][0][0]==c and groups[0][0][3]==m['strand'] and min(z.mapq for z in groups[0][1])>=30 and sum(ov(a,b,z.start,z.end) for z in groups[0][1])>=.6*(b-a))
    continue
   passes.append(len(hs)==1 and hs[0][0]==c and hs[0][3]==m['strand'] and hs[0][6]>=30 and ov(a,b,hs[0][1],hs[0][2])>=.6*(b-a))
  m['reciprocal']=sum(passes)
  x['sequence_pair_state']=x['state']
  if all(passes) and m['strong_forward']:m['confidence']='HIGH'
  if not all(passes) and x['state'] not in ('UNRESOLVED','MULTICOPY_COMPLEX'):x.update(state='UNRESOLVED',reason='pair detected but reciprocal flank evidence is insufficient')
  x['orthology_confidence']=m['confidence']
 write(out/f'{mode}.orthology_mapping.tsv',maps);write(out/f'{mode}.architecture_classifications.tsv',[x for _,_,x in pending])
if __name__=='__main__':main()
