#!/usr/bin/env python3
"""Seven source IRs against all seven target genomes, with uncertainty explicit."""
from pathlib import Path
import sys,re
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plot_common import plt,read,save,BLUE,ORANGE,GRAY,NEAR_BLACK,LIGHT_GRAY
from matplotlib.patches import Rectangle,FancyArrow
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
ROOT=Path(__file__).resolve().parent;DATA=ROOT/'data';OUT=ROOT/'plots'
SP=['human','chimpanzee','bonobo','gorilla','sumatran_orangutan','bornean_orangutan','siamang']
LABEL=['Human','Chimpanzee','Bonobo','Gorilla','Sumatran orangutan','Bornean orangutan','Siamang']
LAB=dict(zip(SP,LABEL))
def chromlabel(chrom):return re.match(r'chr([^_]+)',chrom).group(1)

def native_architectures(calls):
 fig,ax=plt.subplots(figsize=(14,6.5));gap=.7
 for i,sp in enumerate(SP):
  r=calls[calls.species==sp].iloc[0];y=6-i;left=r.arm_len_left/1e6;right=r.arm_len_right/1e6
  ax.add_patch(FancyArrow(0,y,left,0,width=.22,head_width=.36,head_length=.13,length_includes_head=True,color=BLUE))
  ax.add_patch(FancyArrow(left+gap+right,y,-right,0,width=.22,head_width=.36,head_length=.13,length_includes_head=True,color=ORANGE))
  ax.plot([left,left+gap],[y,y],color=GRAY,lw=.8)
  ax.text(left+gap/2,y+.20,f'{r.spacer_len/1e6:.3f} Mb',ha='center',fontsize=8)
  ax.text(left/2,y-.26,f'{left:.3f} Mb',ha='center',fontsize=9)
  ax.text(left+gap+right/2,y-.26,f'{right:.3f} Mb',ha='center',fontsize=9)
  ax.text(5.0,y,f'{r.identity:.2f}%',va='center',ha='center',fontsize=11)
  ax.text(5.55,y,str(r.chromosome),va='center',fontsize=10)
 ax.text(5,6.65,'Arm identity',ha='center',fontsize=11);ax.text(5.55,6.65,'Source chromosome',fontsize=11)
 ax.set_yticks(range(6,-1,-1),LABEL,fontsize=11);ax.set_ylim(-.8,7);ax.set_xlim(-.03,7.7);ax.tick_params(axis='y',length=0);ax.set_xticks([]);ax.spines[:].set_visible(False)
 fig.suptitle('The longest retained IR in each primary assembly',fontsize=16,y=.99)
 fig.text(.5,.025,'Arms are drawn to a common scale; every spacer is compressed to the same visual gap and labelled with its actual length.\nCalls are ranked by mean arm length. Several approach the DW-IRF MaxLength setting of 2 Mb; these are scan maxima.',ha='center',fontsize=10)
 save(fig,OUT,'native_longest_ir_architectures',layout_rect=(0,.08,1,.96))

def matrix(summary):
 fig,axes=plt.subplots(1,2,figsize=(17,9.8))
 for ax,side,title,cmap in [(axes[0],'left','a  Left arm: mapped source sequence','Blues'),(axes[1],'right','b  Right arm: mapped source sequence','Oranges')]:
  values=np.zeros((7,7))
  for r in summary.itertuples(index=False):values[SP.index(r.source_species),SP.index(r.target_species)]=100*float(getattr(r,side+'_mapped_query_fraction'))
  im=ax.imshow(values,cmap=cmap,vmin=0,vmax=100,aspect='equal')
  ax.set_xticks(range(7),LABEL,rotation=45,ha='right',fontsize=10)
  ax.set_yticks(range(7),[f"{LAB[s]}'s longest IR" for s in SP],fontsize=10)
  ax.set_xlabel('Target species',fontsize=12);ax.set_title(title,fontsize=12,pad=17,loc='left')
  for i,src in enumerate(SP):
   for j,target in enumerate(SP):
    r=summary[(summary.source_species==src)&(summary.target_species==target)].iloc[0]
    text='no match' if values[i,j]==0 else f'{values[i,j]:.1f}%'
    color='white' if values[i,j]>60 else NEAR_BLACK
    top=str(r[side+'_top_chromosomes'])
    if values[i,j]>0:
     chrom=top.split(';')[0].split(':')[0];n=int(r[side+'_matching_chromosome_count'])
     text+='\nchr'+chromlabel(chrom)+(f' +{n-1}' if n>1 else '')
    ax.text(j,i,text,ha='center',va='center',fontsize=8,color=color)
  ax.set_xticks(np.arange(-.5,7,1),minor=True);ax.set_yticks(np.arange(-.5,7,1),minor=True);ax.grid(which='minor',color='white',lw=1.2);ax.tick_params(which='minor',bottom=False,left=False)
  cb=fig.colorbar(im,ax=ax,fraction=.042,pad=.025,shrink=.7);cb.set_label('Source-arm bases covered by qualifying alignments (%)',fontsize=10);cb.ax.tick_params(labelsize=9)
 fig.suptitle('Each species’ longest retained IR: sequence distribution across all seven genomes',fontsize=15,y=.99)
 fig.text(.5,.02,'Cells name the chromosome with the greatest source coverage; +n counts additional sampled chromosomes. Genome-wide homology is not orthology.\nNo match means no qualifying alignment, not absence. Matches sample up to 10 secondary alignments per tile; many source calls approach the 2 Mb sweep limit.',ha='center',fontsize=10)
 save(fig,OUT,'seven_by_seven_distribution',layout_rect=(0,.065,1,.96))

def region_matrix(regions):
 states=['native_observed_IR','broad_two_flank_regions','terminal_anchored_regions','terminal_anchor_hint','one_arm_region_only','unresolved']
 colors=['#4F6FAF','#C8DEE8','#CEE0BE','#F1DFBA','#DDDFE3','#F6F6F6']
 names=['Native observed IR','Broad two-flank regions','Terminal anchor inference','Terminal anchor hint','One arm region only','Unresolved']
 values=np.zeros((7,7))
 for r in regions.itertuples(index=False):values[SP.index(r.source_species),SP.index(r.target_species)]=states.index(r.locus_status)
 fig,ax=plt.subplots(figsize=(11,10));ax.imshow(values,cmap=ListedColormap(colors),vmin=-.5,vmax=5.5)
 for r in regions.itertuples(index=False):
  i=SP.index(r.source_species);j=SP.index(r.target_species)
  left='?' if not isinstance(r.left_chrom,str) else 'chr'+chromlabel(r.left_chrom)
  right='?' if not isinstance(r.right_chrom,str) else 'chr'+chromlabel(r.right_chrom)
  text='unresolved' if left==right=='?' else left if left==right else 'L '+left+'\nR '+right
  if str(r.observed_target_native_IR_at_inferred_regions)=='True':text+='\nIR observed'
  ax.text(j,i,text,ha='center',va='center',fontsize=8,color='white' if i==j else NEAR_BLACK)
 ax.set_xticks(range(7),LABEL,rotation=42,ha='right',fontsize=10);ax.set_yticks(range(7),[f"{LAB[s]}'s longest IR" for s in SP],fontsize=10)
 ax.set_xticks(np.arange(-.5,7,1),minor=True);ax.set_yticks(np.arange(-.5,7,1),minor=True);ax.grid(which='minor',color='white',lw=1.2);ax.tick_params(which='minor',bottom=False,left=False)
 ax.set_xlabel('Target species');ax.set_title('Where are the source IR’s flanking genomic neighbourhoods?',fontsize=15,pad=20)
 fig.legend(handles=[Patch(facecolor=c,label=n) for c,n in zip(colors,names)],loc='lower center',bbox_to_anchor=(.56,.075),ncol=3,fontsize=9)
 fig.text(.56,.015,'Colours describe anchor evidence, not conserved IR architecture. Broad brackets can overlap and span many megabases.\nTerminal inference is one-sided; hints have a single independent flank for at least one arm.\n“IR observed” marks the target’s known longest IR lying within both inferred regions; other local IRs are not ruled out.',ha='center',fontsize=9)
 save(fig,OUT,'orthologous_neighbourhoods',layout_rect=(0,.17,1,.98))

def distribution(source,calls,arms,brackets,chroms,hits):
 r=calls[calls.species==source].iloc[0]
 fig,ax=plt.subplots(figsize=(17,8))
 totals=[];offsets={}
 gap=6e6
 for sp in SP:
  offset=0
  for c in chroms[chroms.species==sp].itertuples(index=False):
   offsets[sp,c.chromosome]=offset;offset+=c.chromosome_length_bp+gap
  totals.append(offset)
 maxx=max(totals)/1e9
 for i,sp in enumerate(SP):
  y=6-i
  for c in chroms[chroms.species==sp].itertuples(index=False):
   off=offsets[sp,c.chromosome]/1e9;width=c.chromosome_length_bp/1e9
   ax.add_patch(Rectangle((off,y-.21),width,.42,color=LIGHT_GRAY,alpha=.65,lw=0))
   ax.text(off+width/2,y-.29,chromlabel(c.chromosome),ha='center',va='top',fontsize=5.5,color=GRAY)
  hh=hits[(hits.source_species==source)&(hits.target_species==sp)]
  for side,dy,col in [('left',.015,BLUE),('right',-.18,ORANGE)]:
   intervals={}
   for h in hh[hh.side==side].itertuples(index=False):intervals.setdefault(h.chrom,[]).append((int(h.target_start),int(h.target_end)))
   for ch,iv in intervals.items():
    if (sp,ch) not in offsets:raise ValueError((sp,ch))
    merged=[]
    for s,e in sorted(iv):
     if merged and s<=merged[-1][1]:merged[-1]=(merged[-1][0],max(e,merged[-1][1]))
     else:merged.append((s,e))
    for s,e in merged:
     x=(offsets[sp,ch]+s)/1e9;w=(e-s)/1e9
     if w<.0015:ax.plot([x+w/2],[y+dy+.0825],marker='|',markersize=5,color=col,markeredgewidth=.8)
     else:ax.add_patch(Rectangle((x,y+dy),w,.165,color=col,lw=0))
   b=brackets[(brackets.source_species==source)&(brackets.target_species==sp)&(brackets.side==side)]
   if len(b) and b.iloc[0].orthology_status=='flank_supported_inference':
    v=b.iloc[0];x=(offsets[sp,v.chrom]+v.start)/1e9;z=(offsets[sp,v.chrom]+v.end)/1e9
    ax.plot([x,z],[y+.24,y+.24],color=NEAR_BLACK,lw=1,ls='--');ax.plot([x,z],[y+.24,y+.24],color=NEAR_BLACK,ls='',marker='|',ms=4)
  if sp==source:
   for side in ['left','right']:
    start=int(r[side+'_start'])-1;end=int(r[side+'_end']);x=(offsets[sp,r.chromosome]+start)/1e9
    ax.add_patch(Rectangle((x,y-.24),(end-start)/1e9,.48,fill=False,edgecolor='black',lw=1.4))
  rr=arms[(arms.source_species==source)&(arms.target_species==sp)]
  vals={z.side:100*z.mapped_query_fraction for z in rr.itertuples(index=False)}
  ax.text(maxx+.025,y,f"L {vals['left']:.1f}%\nR {vals['right']:.1f}%",va='center',fontsize=9)
 ax.set_yticks(range(6,-1,-1),LABEL,fontsize=12);ax.set_ylim(-.7,6.7);ax.set_xlim(-.01,maxx+.21)
 ax.set_xticks(np.arange(0,maxx+.01,.5));ax.set_xlabel('Chromosomes concatenated within each species (Gb; 6 Mb visual gaps)',fontsize=11)
 ax.spines[['left','right','top']].set_visible(False);ax.tick_params(axis='y',length=0)
 title=f"{LAB[source]}'s longest retained IR: matches across all seven genomes"
 detail=f"{r.chromosome}  |  arms {r.arm_len_left/1e6:.3f} / {r.arm_len_right/1e6:.3f} Mb  |  spacer {r.spacer_len/1e6:.3f} Mb  |  arm identity {r.identity:.2f}%"
 fig.suptitle(title+'\n'+detail,fontsize=14,y=.99)
 legend=[Line2D([0],[0],color=BLUE,lw=5,label='Source left-arm homology'),Line2D([0],[0],color=ORANGE,lw=5,label='Source right-arm homology'),Line2D([0],[0],color='black',lw=1,ls='--',label='Flank-supported orthology bracket'),Line2D([0],[0],color='black',lw=1.5,label='Native IR coordinates')]
 fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.5,.055),ncol=4,fontsize=10)
 fig.text(.5,.012,'Matches: ≥70% alignment identity and ≥50% of a 50 kb source tile. Mapping samples up to 10 secondary hits.\nIntervals <1.5 Mb appear as positional ticks. Percentages give source-arm coverage, not target-genome coverage.\nMissing matches do not establish absence; brackets are not repeat boundaries.',ha='center',fontsize=9)
 save(fig,OUT,source+'_longest_ir_distribution',layout_rect=(0,.115,1,.92))

def main():
 if '--native-only' in sys.argv:
  native_architectures(read(DATA/'largest_ir_by_genome.tsv'));return
 summary=read(DATA/'comparison_summary.tsv');calls=read(DATA/'largest_ir_by_genome.tsv');arms=read(DATA/'arm_distribution.tsv');brackets=read(DATA/'orthologous_arm_brackets.tsv');chroms=read(DATA/'chromosome_sizes.tsv')
 hits=read(DATA/'mapped_arm_blocks.tsv')
 region_matrix(read(DATA/'locus_regions.tsv'))
 native_architectures(calls)
 matrix(summary)
 for sp in SP:distribution(sp,calls,arms,brackets,chroms,hits)
 print('Saved 10 PDF/PNG figure pairs to',OUT)
if __name__=='__main__':main()
