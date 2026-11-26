#!/usr/bin/env python3
"""Reuse all prior queries; extract only added arms and missing outer flanks."""
import argparse,csv,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--exp',type=Path,required=True);p.add_argument('--scratch',type=Path,required=True);a=p.parse_args()
old=a.scratch.parent/'primate_sv_case_study_20261010'
read=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
rs=read(a.exp/'human_all_paired_ir_loci.tsv');selection={r['candidate_id']:r for r in read(a.exp/'candidate_selection.tsv')}
meta=read(old/'human_extended_queries.tsv');names={r['query'] for r in meta};assert len(names)==len(meta)
handles={};added=[]
def extract(chrom,start,end):
 if chrom not in handles:
  f=a.root/f'data/t2t_hs1/chromosomes/{chrom}.hs1.fa';h=open(f,'rb');head=h.readline();assert head.split()[0]==('>'+chrom).encode();off=h.tell();line=h.readline();bw=len(line.rstrip(b'\r\n'));lw=len(line);full,tail=divmod(f.stat().st_size-off,lw);length=full*bw+max(0,tail-1);handles[chrom]=(h,off,bw,lw,length)
 h,off,bw,lw,length=handles[chrom];start=max(0,start);end=min(length,end)
 if end<=start:return start,end,''
 lo=off+start//bw*lw+start%bw;hi=off+(end-1)//bw*lw+(end-1)%bw+1;h.seek(lo);seq=h.read(hi-lo).replace(b'\n',b'').replace(b'\r',b'').decode().upper();assert len(seq)==end-start
 return start,end,seq
a.scratch.mkdir(parents=True,exist_ok=True)
with open(a.scratch/'additional_queries.fa','w') as f:
 for i,r in enumerate(rs,1):
  cid=f'C{i:03d}';ls,le,rs0,re=[int(r[k]) for k in ['left_start_0based','left_end_0based','right_start_0based','right_end_0based']]
  intervals=[]
  if selection[cid]['new_to_cross_species_scan']=='1':
   intervals += [('L',ls,le),('R',rs0,re),('LO1',ls-100000,ls-50000),('LO2',ls-50000,ls),('RO1',re,re+50000),('RO2',re+50000,re+100000)]
   if rs0-le>=10000:
    mid=(le+rs0)//2;intervals.append(('SP',max(le,mid-25000),min(rs0,mid+25000)))
  if selection[cid]['large_clean_review']=='1':
   for j in range(1,10):
    intervals += [(f'LO{j+2}',ls-(j+1)*100000,ls-j*100000),(f'RO{j+2}',re+j*100000,re+(j+1)*100000)]
  for part,s,e in intervals:
   name=cid+'_'+part
   if name in names:continue
   s,e,seq=extract(r['chrom'],s,e)
   if not seq:continue
   f.write('>'+name+'\n')
   for j in range(0,len(seq),80):f.write(seq[j:j+80]+'\n')
   d=dict(query=name,candidate_id=cid,ir_id=r['ir_id'],part=part,chrom=r['chrom'],start=s,end=e,length=len(seq),n_fraction=seq.count('N')/len(seq))
   added.append(d);meta.append(d);names.add(name)
with open(a.scratch/'human_extended_queries.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(meta[0]),delimiter='\t');w.writeheader();w.writerows(meta)
(a.exp/'query_preparation_audit.json').write_text(json.dumps(dict(additional_queries=len(added),additional_bases=sum(r['length'] for r in added),queries_with_N=sum(r['n_fraction']>0 for r in added),total_reused_and_new_queries=len(meta)),indent=2)+'\n')
print((a.exp/'query_preparation_audit.json').read_text())
