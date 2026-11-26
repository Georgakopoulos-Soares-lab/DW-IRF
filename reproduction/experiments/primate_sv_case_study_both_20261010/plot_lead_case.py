#!/usr/bin/env python3
"""Observed C034 IR geometry and HPRC reported cuts; no ancestral-state labels."""
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT=Path(__file__).resolve().parent;ROOT=OUT.parents[1]
read=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
human=read(OUT/'human_all_paired_ir_loci.tsv')[33]
species=['human','chimpanzee','bonobo','gorilla','sumatran_orangutan','bornean_orangutan','siamang']
names=['Human','Chimpanzee','Bonobo','Gorilla','Sumatran orangutan','Bornean orangutan','Siamang']
data=[human]
for sp in species[1:]:
 data.append(next(r for r in read(OUT/f'{sp}.candidate_ir_calls.tsv') if r['candidate_id']=='C034' and r['rank_within_window']=='1'))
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
structure.set_title('B  Observed IR architecture',loc='left',fontweight='bold')
for i,r in enumerate(data):
 l,t,g=[int(r[k])/1000 for k in ['arm_len_left','arm_len_right','spacer_len']];identity=float(r['identity_pct'])
 if i==0:structure.axhspan(-.45,.45,color='#eef3f6',zorder=-1)
 structure.arrow(0,i,l,0,width=.13,head_width=.25,head_length=.45,length_includes_head=True,color='#34888e')
 structure.plot([l,l+g],[i,i],color='#777777',lw=1.1)
 structure.arrow(l+g+t,i,-t,0,width=.13,head_width=.25,head_length=.45,length_includes_head=True,color='#6e71a8')
 structure.text(l/2,i+.3,f'{l:.1f}',ha='center',fontsize=8)
 structure.text(l+g+t/2,i+.3,f'{t:.1f}',ha='center',fontsize=8)
 structure.text(l+g/2,i-.22,f'{g:.3f}' if g<1 else f'{g:.1f}',ha='center',fontsize=8,color='#555555')
 structure.text(26.2,i,f'{identity:.2f}%',va='center',fontsize=9)
structure.text(26.2,-.55,'Identity',fontsize=9)
structure.set_xlim(-.5,31);structure.set_ylim(6.7,-.7);structure.set_yticks([])
structure.set_xlabel('Position relative to left-arm start (kb)')
structure.spines['left'].set_visible(False)
scatter.set_title('C  Human PAV call boundaries',loc='left',fontweight='bold')
for pair,ms in cuts.items():
 r=ms[0];conf=any(events[m['event_id']]['confidence_status']=='both_confident' for m in ms)
 scatter.scatter(int(r['left_breakpoint'])-int(human['left_start_0based']),int(human['right_end_0based'])-int(r['right_breakpoint']),s=25+22*len(ms),color='#347b96' if conf else '#db9345',edgecolor='white',linewidth=.7,alpha=.85)
scatter.plot([0,10],[0,10],'--',lw=1,color='#888888',zorder=-1)
scatter.set_xlim(-.5,10.5);scatter.set_ylim(-.5,10.5);scatter.set_aspect('equal')
scatter.set_xlabel('Distance inside left outer arm edge (bp)')
scatter.set_ylabel('Distance inside right outer arm edge (bp)')
scatter.text(.04,.97,f"{human['n_samples']} carriers; {human['n_confident_samples']} both-confident\n{len(cuts)} exact cut representations",transform=scatter.transAxes,va='top',fontsize=9)
scatter.legend(handles=[Line2D([],[],marker='o',ls='',color='#347b96',label='Seen in both-confident subset'),Line2D([],[],marker='o',ls='',color='#db9345',label='Additional cut representations')],frameon=False,fontsize=8,loc='lower right')
fig.suptitle('SNX6-region IR: primate spacer variation and human inversion-associated cuts',fontsize=15,fontweight='bold')
fig.supxlabel('Arrow/gap labels in kb. One primary assembly per species. PAV boundaries cluster near outer arm edges; junctions are not resolved here. Bubbles indicate record multiplicity.',fontsize=8)
plots=OUT/'plots';plots.mkdir(exist_ok=True)
fig.savefig(plots/'lead_C034_case_study.png',dpi=190)
fig.savefig(plots/'lead_C034_case_study.pdf')
print('Saved lead_C034_case_study PNG/PDF')
