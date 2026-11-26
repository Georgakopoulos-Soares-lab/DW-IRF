"""Conservative fragment chaining and placement inventory from retained PAFs."""
from collections import defaultdict
from dataclasses import dataclass
@dataclass(frozen=True)
class Segment:
 qlen:int; qs:int; qe:int; strand:str; chrom:str; start:int; end:int; matches:int; columns:int; mapq:int
 @property
 def oriented(self):return (self.start,self.end) if self.strand=='+' else (-self.end,-self.start)
def load(path):
 d=defaultdict(list)
 with open(path) as f:
  for line in f:
   x=line.split('\t')
   d[x[0]].append(Segment(*map(int,x[1:4]),x[4],x[5],*map(int,x[7:12])))
 return d
def compatible(a,b):
 if b.qe<=a.qe or b.oriented[1]<=a.oriented[1]:return False
 if (a.chrom,a.strand,a.qlen)!=(b.chrom,b.strand,b.qlen):return False
 dq=b.qs-a.qe;dt=b.oriented[0]-a.oriented[1]
 return -100<=dq<=10000 and -100<=dt<=10000 and abs(dq-dt)<=5000
def placements(raw):
 s=sorted((a for a in raw if a.qe-a.qs>=500 and a.columns and a.matches/a.columns>=.70),key=lambda a:(a.qs,a.qe,a.chrom,a.oriented))
 paths=[]
 for a in s:
  paths.append([(a,)]+[best+(a,) for j,b in enumerate(s[:len(paths)]) if compatible(b,a) for best in paths[j]])
 # Keep alternatives; reject the query conservatively rather than truncate an explosive graph.
  if sum(map(len,paths))>10000:return [],True
 out=[]
 for group in paths:
  for chain in group:
   cov=(chain[0].qe-chain[0].qs+sum(b.qe-max(a.qe,b.qs) for a,b in zip(chain,chain[1:])))/chain[0].qlen
   if cov>=.65 and sum(a.matches for a in chain)>=.8*sum(a.columns for a in chain):
    out.append((chain,cov))
 return out,False
def bounds(chain):
 a=chain[0];return a.chrom,min(x.start for x in chain),max(x.end for x in chain),a.strand
def overlap(a,b):return a[0]==b[0] and a[3]==b[3] and min(a[2],b[2])>max(a[1],b[1])
def ordered(a,b):return a[0]==b[0] and a[3]==b[3] and (a[2]<=b[1] if a[3]=='+' else b[2]<=a[1])
def inventory(hits,locus):
 alternatives=[]; weak=[]; overflow=False
 for k in (10000,50000):
  l,ol=placements(hits[locus+'U'+str(k)]);r,orr=placements(hits[locus+'D'+str(k)])
  overflow|=ol or orr;weak.append((len(l),len(r)))
  for a,ac in l:
   for b,bc in r:
    u,v=bounds(a),bounds(b)
    if ordered(u,v):
     alternatives.append(dict(scale=k,up=u,down=v,up_chain=a,down_chain=b,up_coverage=ac,down_coverage=bc))
 groups=[]
 for x in sorted(alternatives,key=lambda x:(min(x['up_coverage'],x['down_coverage']),-len(x['up_chain'])-len(x['down_chain'])),reverse=True):
  for group in groups:
   y=group[0]
   if overlap(x['up'],y['up']) and overlap(x['down'],y['down']):
    group.append(x);break
  else:groups.append([x])
 return groups,weak,overflow
