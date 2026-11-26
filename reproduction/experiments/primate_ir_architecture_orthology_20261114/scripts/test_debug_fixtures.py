"""Controlled copy/strand fixtures; confirm real PAF orientation with minimap2."""
import os,random,subprocess,tempfile
from pathlib import Path
os.environ.setdefault('WORK','/work');os.environ.setdefault('SCRATCH','/scratch')
from pilot import distinct,choose,label
def h(a,b,s='+'):return 'chr1',a,b,s,1.,1.,60
assert len(distinct([h(0,1000),h(2,999,'-')]))==1
assert len(distinct([h(0,1000)]))==1
assert len(distinct([h(0,1000),h(11000,12000),h(22000,23000)]))==3
assert choose([h(21000,22000,'-')],[h(0,1000,'-')])
assert label(h(0,1000),h(11000,12000,'-'),10000,1000,1000,2)==label(h(0,1000,'-'),h(11000,12000),10000,1000,1000,2)
r=random.Random(20261114);a=''.join(r.choices('ACGT',k=5000));rc=a.translate(str.maketrans('ACGT','TGCA'))[::-1]
with tempfile.TemporaryDirectory() as tmp:
 p=Path(tmp)
 (p/'a.fa').write_text('>a\n'+a+'\n')
 for seq,strand in [(a,'+'),(rc,'-')]:
  (p/'b.fa').write_text('>b\n'+seq+'\n')
  z=subprocess.check_output(['minimap2','-t1','-xasm20','-c',str(p/'a.fa'),str(p/'b.fa')],stderr=subprocess.DEVNULL,text=True).splitlines()[0].split('\t')
  assert z[4]==strand and (int(z[3])-int(z[2]))/int(z[1])>=.99 and int(z[9])==int(z[10])
print('PASS: inverted/direct sequence, single-copy, duplicate-hit, multicopy and reverse flank fixtures')
