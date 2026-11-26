#!/usr/bin/env python3
"""C022 sequence-validated homologous blocks and human PAV cuts."""
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT=Path(__file__).resolve().parent;ROOT=OUT.parents[1]
read=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
human=read(OUT/'human_all_paired_ir_loci.tsv')[21]
species=['human','chimpanzee','bonobo','gorilla','sumatran_orangutan','bornean_orangutan','siamang']
names=['Human','Chimpanzee','Bonobo','Gorilla','Sumatran orangutan','Bornean orangutan','Siamang']
data=[dict(blocks=[(0,int(human['arm_len_left'])/1000,'+'),((int(human['arm_len_left'])+int(human['spacer_len']))/1000,(int(human['arm_len_left'])+int(human['spacer_len'])+int(human['arm_len_right']))/1000,'-')],identity=f"{float(human['identity_pct']):.2f}% IRF")]
for sp in species[1:]:
 pairs=[r for r in read(OUT/f'{sp}.homologous_pair_validation.tsv') if r['candidate_id']=='C022' and r['validation_status']=='validated']
 w=next(r for r in read(OUT/f'{sp}.orthology_windows.tsv') if r['candidate_id']=='C022')
 hits=[r for r in read(OUT/f'{sp}.locus_arm_hits.tsv') if r['candidate_id']=='C022' and r['query']=='C022_L']
 coords={(int(r[f'block{i}_start']),int(r[f'block{i}_end'])) for r in pairs for i in [1,2]}
 blocks=[]
 if coords:
  lo=min(s for s,e in coords);hi=max(e for s,e in coords)
  for s,e in coords:
   h=next(h for h in hits if int(h['ts'])==s and int(h['te'])==e)
   if w['locus_strand']=='+':blocks.append(((s-lo)/1000,(e-lo)/1000,h['strand']))
   else:blocks.append(((hi-e)/1000,(hi-s)/1000,'-' if h['strand']=='+' else '+'))
 blocks.sort()
 ids=[float(r['identity_pct']) for r in pairs]
 identity=(f'{min(ids):.2f}–{max(ids):.2f}%' if len(ids)>1 else f'{ids[0]:.2f}%') if ids else ''
 data.append(dict(blocks=blocks,identity=identity))
events={r['event_id']:r for r in read(ROOT/'experiments/hprc_r2_pav_inversion_ir_broad_20261010/results/inversions_with_ir_and_confidence.tsv')}
maps=[r for r in read(ROOT/'experiments/hprc_r2_pav_inversion_ir_broad_20261010/results/inversion_ir_mapping.tsv') if r['chrom']==human['chrom'] and r['ir_raw_call_id']==human['raw_call_id']]
cuts=defaultdict(list)
for r in maps:cuts[int(r['left_breakpoint']),int(r['right_breakpoint'])].append(r)
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(15,5.5),layout='constrained')
gs=fig.add_gridspec(1,3,width_ratios=[2.6,5.7,4.6])
tree=fig.add_subplot(gs[0]);structure=fig.add_subplot(gs[1]);scatter=fig.add_subplot(gs[2])
tree.set_title('A  Species relationships',loc='left',fontweight='bold')
leaf={s:(4,i) for i,s in enumerate(species)}
def join(x,children):
 ys=[y for _,y in children];tree.plot([x,x],[min(ys),max(ys)],color='#555555',lw=1.2)
 for cx,cy in children:tree.plot([x,cx],[cy,cy],color='#555555',lw=1.2)
 return x,sum(ys)/len(ys)
pan=join(3.5,[leaf['chimpanzee'],leaf['bonobo']]);hp=join(3.0,[leaf['human'],pan]);african=join(2.5,[hp,leaf['gorilla']]);pongo=join(2.3,[leaf['sumatran_orangutan'],leaf['bornean_orangutan']]);apes=join(1.6,[african,pongo]);join(.6,[apes,leaf['siamang']])
for i,name in enumerate(names):tree.text(4.15,i,name,va='center',fontsize=9)
tree.set_xlim(.2,8.9);tree.set_ylim(6.7,-.7);tree.axis('off')
tree.text(.6,6.6,'Cladogram; branch lengths not to scale',fontsize=8,color='#666666')
structure.set_title('B  Human IR and homologous block copies',loc='left',fontweight='bold')
for i,r in enumerate(data):
 if i==0:structure.axhspan(-.45,.45,color='#eef3f6',zorder=-1)
 if not r['blocks']:
  structure.text(0,i,'Paired arm architecture unresolved',va='center',fontsize=9,color='#777777');continue
 cursor=0;previous_end=None
 for start,end,strand in r['blocks']:
  if previous_end is not None:
   gap=start-previous_end;drawgap=min(gap,100)
   structure.plot([cursor,cursor+drawgap],[i,i],color='#777777',lw=1.1)
   structure.text(cursor+drawgap/2,i-.22,f'{gap:.1f}',ha='center',fontsize=8,color='#555555')
   if gap>100:structure.text(cursor+drawgap/2,i,'//',ha='center',va='center',fontsize=10,color='#555555',bbox=dict(facecolor='white',edgecolor='none',pad=.2))
   cursor+=drawgap
  length=end-start
  structure.arrow(cursor if strand=='+' else cursor+length,i,length if strand=='+' else -length,0,width=.13,head_width=.25,head_length=4,length_includes_head=True,color='#34888e' if strand=='+' else '#6e71a8')
  structure.text(cursor+length/2,i+.3,f'{length:.1f}',ha='center',fontsize=8)
  cursor+=length;previous_end=end
 structure.text(475,i,r['identity'],va='center',fontsize=8)
structure.text(475,-.55,'Identity',fontsize=9)
structure.set_xlim(-5,605);structure.set_ylim(6.7,-.7);structure.set_yticks([]);structure.set_xticks([])
structure.spines['left'].set_visible(False);structure.spines['bottom'].set_visible(False)
structure.text(0,6.6,'Block lengths to scale; gaps >100 kb compressed (//). Labels in kb.',fontsize=8,color='#555555')
scatter.set_title('C  Human PAV breakpoint correspondence',loc='left',fontweight='bold')
for pair,ms in cuts.items():
 r=ms[0];conf=any(events[m['event_id']]['confidence_status']=='both_confident' for m in ms)
 scatter.scatter(float(r['u_left']),float(r['u_right_reversed']),s=25+22*len(ms),color='#347b96' if conf else '#db9345',edgecolor='white',linewidth=.7,alpha=.85)
scatter.plot([0,1],[0,1],'--',lw=1,color='#888888',zorder=-1)
scatter.set_xlim(-.04,1.04);scatter.set_ylim(-.04,1.04);scatter.set_aspect('equal')
scatter.set_xlabel('Normalized left-arm cut position')
scatter.set_ylabel('Normalized right-arm cut position, reversed')
scatter.text(.04,.97,f"{human['n_samples']} carriers; {human['n_confident_samples']} both-confident\n{len(cuts)} exact cut representations",transform=scatter.transAxes,va='top',fontsize=9)
scatter.legend(handles=[Line2D([],[],marker='o',ls='',color='#347b96',label='Seen in both-confident subset'),Line2D([],[],marker='o',ls='',color='#db9345',label='Additional cut representations')],frameon=False,fontsize=8,loc='lower right')
fig.suptitle('TRIM43/GPAT2-region IR: primate copy orientation and human inversion-associated cuts',fontsize=15,fontweight='bold')
fig.supxlabel('Human arrows: catalogue IR arms. Nonhuman arrows: validated human-arm-like blocks, not IRF arm boundaries. Gorilla orthology is moderate. PAV cuts do not resolve junctions or recurrent origins.',fontsize=8)
plots=OUT/'plots';plots.mkdir(exist_ok=True)
fig.savefig(plots/'lead_C022_case_study.png',dpi=190)
fig.savefig(plots/'lead_C022_case_study.pdf')
print('Saved lead_C022_case_study PNG/PDF')
