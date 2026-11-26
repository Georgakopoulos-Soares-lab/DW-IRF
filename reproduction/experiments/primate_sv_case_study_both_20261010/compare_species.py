#!/usr/bin/env python3
"""Find flank-supported orthologous windows and reuse completed IR calls.
All output calls are candidate architectural matches, pending locus inspection.
"""
import argparse,csv,subprocess,json,math,heapq,itertools
from pathlib import Path
from collections import defaultdict
from bisect import bisect_right
p=argparse.ArgumentParser();p.add_argument('--exp',type=Path,required=True);p.add_argument('--scratch',type=Path,required=True);p.add_argument('--species',required=True);p.add_argument('--extended',action='store_true');a=p.parse_args()
read=lambda f:list(csv.DictReader(open(f),delimiter='\t'))
rs=read(a.exp/'human_all_paired_ir_loci.tsv');qs={r['query']:r for r in read(a.scratch/('human_extended_queries.tsv' if a.extended else 'human_queries.tsv'))};human={f'C{i:03d}':r for i,r in enumerate(rs,1)}
hits=defaultdict(list)
paf_paths=[a.exp/f'{a.species}.human_queries.paf']+([a.exp/f'{a.species}.extended_flanks.paf'] if a.extended else [])
for paf_path in paf_paths:
 with open(paf_path) as h:
  paf_lines=h.readlines()
 for l in paf_lines:
  f=l.rstrip().split('\t');tags={x.split(':',2)[0]:x.split(':',2)[2] for x in f[12:]}
  d=dict(query=f[0],qlen=int(f[1]),qs=int(f[2]),qe=int(f[3]),strand=f[4],chrom=f[5],tlen=int(f[6]),ts=int(f[7]),te=int(f[8]),matches=int(f[9]),alnlen=int(f[10]),mapq=int(f[11]),primary=tags.get('tp')=='P')
  d['qfrac']=(d['qe']-d['qs'])/d['qlen'];d['identity']=d['matches']/d['alnlen'];hits[f[0]].append(d)
windows=[];outputs=[];armrows=[]
def good(h):return h['qfrac']>=.5 and h['identity']>=.8 and h['mapq']>=10 and h['primary']
def boundary(h,part,r):
 q=qs[h['query']]
 if part.startswith('LO'):
  delta=h['qlen']-h['qe']+int(r['left_start_0based'])-int(q['end'])
  return h['te']+delta if h['strand']=='+' else h['ts']-delta
 delta=h['qs']+int(q['start'])-int(r['right_end_0based'])
 return h['ts']-delta if h['strand']=='+' else h['te']+delta
for cid,r in human.items():
 lo=[h for q,hh in hits.items() if q.startswith(cid+'_LO') for h in hh if good(h)];ro=[h for q,hh in hits.items() if q.startswith(cid+'_RO') for h in hh if good(h)]
 pairs=[]
 span=int(r['right_end_0based'])-int(r['left_start_0based'])
 for l,t in itertools.product(lo,ro):
  if l['chrom']!=t['chrom'] or l['strand']!=t['strand']:continue
  bL=boundary(l,l['query'].split('_')[1],r);bR=boundary(t,t['query'].split('_')[1],r)
  if (bR-bL)*(1 if l['strand']=='+' else -1)<=0:continue
  if abs(bR-bL)>max(span*5,span+5000000):continue
  # Prefer high-quality anchors and independent corroborating outer flanks.
  corroborate=sum(h['chrom']==l['chrom'] and h['strand']==l['strand'] and abs(boundary(h,h['query'].split('_')[1],r)-(bL if h['query'].split('_')[1].startswith('LO') else bR))<30000 for h in lo+ro)
  distance=abs(int(qs[l['query']]['end'])-int(r['left_start_0based']))+abs(int(qs[t['query']]['start'])-int(r['right_end_0based']))
  score=(min(corroborate,4),min(l['mapq'],t['mapq']),-distance,min(l['qfrac'],t['qfrac']),l['matches']+t['matches'])
  pairs.append((score,l,t,bL,bR))
 out=dict(species=a.species,candidate_id=cid,ir_id=r['ir_id'],orthology_status='unresolved',chrom='',window_start='',window_end='',locus_strand='',anchor_min_mapq='',anchor_min_qfrac='',corroborating_flanks='',target_bracket_span='',human_span=span,n_catalogue_calls=0,n_arm_supported_calls=0,homologous_block_architecture='unresolved')
 if not pairs:outputs.append(out);continue
 score,l,t,bL,bR=max(pairs,key=lambda x:x[0]);ncor=score[0]
 strong=min(l['mapq'],t['mapq'])>=20 and min(l['qfrac'],t['qfrac'])>=.8 and ncor>=3
 out.update(orthology_status='strong_flank_inference' if strong else 'moderate_flank_inference',chrom=l['chrom'],window_start=max(0,min(bL,bR,l['te'] if l['strand']=='+' else l['ts'],t['ts'] if t['strand']=='+' else t['te'])-20000),window_end=min(l['tlen'],max(bL,bR,l['te'] if l['strand']=='+' else l['ts'],t['ts'] if t['strand']=='+' else t['te'])+20000),locus_strand=l['strand'],anchor_min_mapq=min(l['mapq'],t['mapq']),anchor_min_qfrac=min(l['qfrac'],t['qfrac']),corroborating_flanks=ncor,target_bracket_span=abs(bR-bL))
 whits=[h for part in ['L','R'] for h in hits[cid+'_'+part] if h['chrom']==out['chrom'] and h['ts']<out['window_end'] and h['te']>out['window_start'] and h['qfrac']>=.3 and h['identity']>=.8]
 out['_armhits']=whits;out['_heap']=[]
 # Architecture of spatially distinct blocks homologous to the *same* human left arm.
 lh=sorted([h for h in whits if h['query']==cid+'_L' and h['qfrac']>=.6],key=lambda h:-h['matches']);clusters=[]
 for h in lh:
  if any(max(0,min(h['te'],v['te'])-max(h['ts'],v['ts']))>=.5*min(h['te']-h['ts'],v['te']-v['ts']) for v in clusters):continue
  clusters.append(h)
 orientations=set()
 for x,y in itertools.combinations(clusters,2):
  if max(x['ts'],y['ts'])<min(x['te'],y['te']):continue
  orientations.add('direct' if x['strand']==y['strand'] else 'inverted')
 if orientations:out['homologous_block_architecture']='+'.join(sorted(orientations))+'_alignment_supported'
 elif clusters:out['homologous_block_architecture']='one_aligned_block_no_absence_claim'
 for h in whits:armrows.append(dict(species=a.species,candidate_id=cid,ir_id=r['ir_id'],**h))
 outputs.append(out);windows.append(out)
bychrom=defaultdict(list)
for w in windows:bychrom[w['chrom']].append(w)
index={}
for c,ws in bychrom.items():
 ws.sort(key=lambda w:w['window_start']);ends=[];m=-1
 for w in ws:m=max(m,w['window_end']);ends.append(m)
 index[c]=(ws,[w['window_start'] for w in ws],ends)
manifest={r['species']:r for r in read(a.exp.parent/'t2t_primate_dwirf_comparison_20260913/comparative_summary/catalogue_manifest.tsv')}
path=manifest[a.species]['catalogue'];proc=None
if path.endswith('.zst'):proc=subprocess.Popen(['zstdcat',path],stdout=subprocess.PIPE,text=True);h=proc.stdout
else:h=open(path)
head=h.readline().rstrip().split('\t');ix={k:i for i,k in enumerate(head)};counter=0
for line in h:
 f=line.rstrip().split('\t');chrom=f[ix['chrom']]
 if chrom not in index:continue
 ls=int(f[ix['left_start']])-1;le=int(f[ix['left_end']]);rs0=int(f[ix['right_start']])-1;re=int(f[ix['right_end']]);mn=int(f[ix['min_arm_len']])
 ws,starts,ends=index[chrom];j=bisect_right(starts,ls)-1
 while j>=0 and ends[j]>=re:
  w=ws[j];j-=1
  if w['window_end']<re:continue
  hm=human[w['candidate_id']];humanmin=int(hm['min_arm_len'])
  if mn<1000:continue
  w['n_catalogue_calls']+=1
  support=[]
  for s,e in [(ls,le),(rs0,re)]:
   support.append(max([min(1,max(0,min(e,x['te'])-max(s,x['ts']))/min(e-s,x['qlen'])) for x in w['_armhits']]+[0]))
  human_fractions=[]
  for s,e in [(ls,le),(rs0,re)]:
   human_fractions.append(max([max(0,min(e,x['te'])-max(s,x['ts']))/(x['te']-x['ts'])*x['qfrac'] for x in w['_armhits']]+[0]))
  supported=min(support)>=.25
  if supported:w['n_arm_supported_calls']+=1
  score=(int(supported),min(support)*min(2,math.sqrt(mn/humanmin)),mn,float(f[ix['identity']]))
  d=dict(species=a.species,candidate_id=w['candidate_id'],human_ir_id=hm['ir_id'],raw_call_id=f[ix['raw_call_id']],chrom=chrom,left_start_0based=ls,left_end_0based=le,right_start_0based=rs0,right_end_0based=re,arm_len_left=le-ls,arm_len_right=re-rs0,spacer_len=rs0-le,identity_pct=f[ix['identity']],indel_pct=f[ix['indel_pct']],orientation=f[ix['orientation']],human_arm_support_L=support[0],human_arm_support_R=support[1],human_arm_fraction_L=human_fractions[0],human_arm_fraction_R=human_fractions[1],arm_supported=supported,rank_score=score[1])
  counter+=1;item=(score,counter,d)
  if len(w['_heap'])<20:heapq.heappush(w['_heap'],item)
  elif score>w['_heap'][0][0]:heapq.heapreplace(w['_heap'],item)
h.close()
if proc:assert proc.wait()==0
callrows=[]
for w in windows:
 for rank,(_,_,d) in enumerate(sorted(w['_heap'],reverse=True),1):d['rank_within_window']=rank;callrows.append(d)
for o in outputs:o.pop('_heap',None);o.pop('_armhits',None)
def write(name,data):
 if not data:return
 with open(a.exp/name,'w') as h:
  w=csv.DictWriter(h,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
write(f'{a.species}.orthology_windows.tsv',outputs);write(f'{a.species}.candidate_ir_calls.tsv',callrows);write(f'{a.species}.locus_arm_hits.tsv',armrows)
print(json.dumps(dict(species=a.species,candidates=len(outputs),flank_windows=len(windows),strong_windows=sum(o['orthology_status']=='strong_flank_inference' for o in outputs),retained_candidate_calls=len(callrows))))
