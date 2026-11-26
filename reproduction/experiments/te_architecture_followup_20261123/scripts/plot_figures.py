"""Publication figures from saved numerical tables; no inference is recomputed here."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter, FuncFormatter
import numpy as np
import pandas as pd
from common import EXP, LABELS
BLUE='#286480';RUST='#a14e36';GRAY='#687680';LIGHT='#d7e7ee';INK='#202e38'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,'axes.labelcolor':INK,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#bac5cc','xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42})
def read(name):return pd.read_csv(EXP/f'results/{name}.tsv',sep='\t')
def save(fig,name,frames):
    (EXP/'figures').mkdir(exist_ok=True)
    for ext in ['pdf','png']:fig.savefig(EXP/f'figures/{name}.{ext}',dpi=320,facecolor='white',bbox_inches='tight')
    for key,frame in frames.items():frame.to_csv(EXP/f'figures/{name}.{key}.source.tsv',sep='\t',index=False)
    plt.close(fig)
def decorate(ax,axis='x'):
    ax.set_axisbelow(True);ax.grid(axis=axis,color='#e7edf0',linewidth=.8)
def horizontal(ax,values,lo,hi,positions,color):
    ax.barh(positions,values,height=.57,color=color)
    ax.errorbar(values,positions,xerr=[values-lo,hi-values],fmt='none',color=INK,capsize=3,linewidth=1.1)
def fold_axis(ax):
    ax.axvline(1,color=GRAY,linestyle='--',linewidth=1)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}×'))
    decorate(ax)

comparison=read('alu_enrichment_comparison').query("universe=='all_primary'")
ordered=pd.concat([comparison.query("catalogue=='external' and cohort=='≥200'"),comparison.query("catalogue=='external' and cohort=='≥1000'"),comparison.query("catalogue=='DW-IRF'")])
fig,axs=plt.subplots(1,2,figsize=(11,3.8),gridspec_kw={'width_ratios':[1.12,1]},layout='constrained')
labels=['Fernández-Luna\nArms ≥200 bp','Fernández-Luna\nArms ≥1 kb','DW-IRF\nArms ≥1 kb']
a=ordered[ordered.label=='Alu'];y=np.arange(3)
horizontal(axs[0],a.enrichment,a.chromosome_ci_low,a.chromosome_ci_high,y,[BLUE,BLUE,RUST])
for i,row in enumerate(a.itertuples()):axs[0].text(row.chromosome_ci_high+.055,i,f'{row.enrichment:.2f}×',va='center',fontsize=10)
axs[0].set(yticks=y,yticklabels=labels,ylim=(2.5,-.5),xlim=(0,2.45),xlabel='Alu genomic-base enrichment')
axs[0].set_title('a   All Alu elements',loc='left',weight='bold',pad=15);fold_axis(axs[0])
for i,(clade,color) in enumerate(zip(['AluJ','AluS','AluY'],['#abc8d6',BLUE,RUST])):
    z=ordered[ordered.label==clade]
    pos=y+(i-1)*.23;axs[1].barh(pos,z.enrichment,height=.20,color=color,label=clade)
    axs[1].errorbar(z.enrichment,pos,xerr=[z.enrichment-z.chromosome_ci_low,z.chromosome_ci_high-z.enrichment],fmt='none',color=INK,capsize=2,linewidth=.8)
axs[1].set(yticks=y,yticklabels=['≥200 bp','≥1 kb','DW-IRF ≥1 kb'],ylim=(2.5,-.5),xlabel='Alu genomic-base enrichment')
axs[1].set_title('b   Alu lineages',loc='left',weight='bold',pad=15);fold_axis(axs[1]);axs[1].legend(frameon=False,ncol=3,loc='lower right',fontsize=9)
save(fig,'A_alu_catalogue_comparison',{'data':ordered})

strata=read('alu_length_identity_stratification')
z=pd.concat([strata.query("catalogue=='external' and universe=='all_primary' and label=='Alu' and cohort==@s") for s in ['200–399','400–999','≥1000']])
fig,ax=plt.subplots(figsize=(7.8,4.0),layout='constrained');x=np.arange(3)
ax.bar(x,z.enrichment,color=BLUE,width=.58)
ax.errorbar(x,z.enrichment,yerr=[z.enrichment-z.chromosome_ci_low,z.chromosome_ci_high-z.enrichment],fmt='none',color=INK,capsize=3)
for i,row in enumerate(z.itertuples()):ax.text(i,row.chromosome_ci_high+.18,f'{row.enrichment:.2f}×',ha='center',fontsize=11,weight='bold')
ax.axhline(1,color=GRAY,linestyle='--',linewidth=1)
ax.set_xticks(x,[f'{s} bp\n{int(n):,} pairs · {b/1e6:.1f} Mb' for s,n,b in zip(z.cohort,z.pairs,z.arm_bp)])
ax.set(ylim=(0,9),ylabel='Alu genomic-base enrichment',xlabel='Shorter arm length · unique arm coverage')
ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}×'));decorate(ax,'y')
ax.set_title('Alu enrichment changes sharply with arm length',loc='left',weight='bold',pad=14)
save(fig,'B_alu_arm_length',{'data':z})
# Identity sensitivity uses identical backgrounds within each length class.
fig,ax=plt.subplots(figsize=(8,4),layout='constrained')
frames=[]
for j,(identity,color) in enumerate([('identity_80–<90',BLUE),('identity_≥90',RUST)]):
    s=pd.concat([strata.query("catalogue=='external' and universe=='all_primary' and label=='Alu' and cohort==@name") for name in [f'{v};{identity}' for v in ['200–399','400–999','≥1000']]])
    frames.append(s)
    positions=x+(j-.5)*.30
    ax.bar(positions,s.enrichment,width=.27,color=color,label='80–<90% identity' if j==0 else '≥90% identity')
    ax.errorbar(positions,s.enrichment,yerr=[s.enrichment-s.chromosome_ci_low,s.chromosome_ci_high-s.enrichment],fmt='none',color=INK,capsize=2,linewidth=.9)
ax.axhline(1,color=GRAY,linestyle='--',linewidth=1);ax.set(xticks=x,xticklabels=['200–399 bp','400–999 bp','≥1 kb'],ylabel='Alu genomic-base enrichment',xlabel='Shorter arm length');decorate(ax,'y');ax.legend(frameon=False)
save(fig,'B_supplement_alu_identity',{'data':pd.concat(frames)})

lengths=read('l1_subfamily_arm_lengths')
fig,axs=plt.subplots(1,2,figsize=(11,6.6),sharey=True,layout='constrained')
for ax,category,title in zip(axs,['any_overlap','dominant_0.5'],['a   Any overlap with focal L1','b   Focal L1 occupies ≥50% and has largest repeat share']):
    d=lengths[lengths.category==category].set_index('subfamily').reindex(LABELS)
    boxes=[dict(med=r.median_length/1000,q1=r.p25_length/1000,q3=r.p75_length/1000,whislo=r.p10_length/1000,whishi=r.p90_length/1000) for r in d.itertuples()]
    ax.bxp(boxes,positions=np.arange(15),orientation='horizontal',showfliers=False,patch_artist=True,widths=.56,boxprops={'facecolor':LIGHT,'edgecolor':BLUE},medianprops={'color':BLUE,'linewidth':1.8},whiskerprops={'color':BLUE},capprops={'color':BLUE})
    ax.set_xscale('log');ax.set(xlim=(.9,10),ylim=(14.65,-.65),xlabel='Full arm length (kb)',yticks=np.arange(15),yticklabels=LABELS)
    ax.set_xticks([1,2,5,10],['1','2','5','10']);ax.set_title(title,loc='left',fontsize=10,weight='bold',pad=15);decorate(ax)
axs[0].set_ylabel('L1 subfamily · youngest at top')
save(fig,'C_l1_full_arm_lengths',{'data':lengths})

cum=read('l1_cumulative_contribution');bounds=[1000,2000,5000,10000,50000,100000,500000,2000000]
fig,axs=plt.subplots(1,3,figsize=(11.4,6.3),sharey=True,layout='constrained')
for ax,col,title in zip(axs,['cumulative_arm_fraction','cumulative_summed_base_fraction','cumulative_unique_base_fraction'],['a   Fraction of arm occurrences','b   Fraction of summed arm lengths','c   Fraction of unique genomic bases']):
    mat=cum.pivot(index='subfamily',columns='max_arm_length',values=col).reindex(index=LABELS,columns=bounds)
    im=ax.imshow(mat,vmin=0,vmax=1,cmap='Blues',aspect='auto',interpolation='nearest')
    ax.set(yticks=np.arange(15),yticklabels=LABELS,xticks=np.arange(len(bounds)),xticklabels=['1','2','5','10','50','100','500','2,000'],xlabel='Include arms up to length (kb)')
    ax.set_title(title,loc='left',fontsize=10,weight='bold',pad=14)
fig.colorbar(im,ax=axs,shrink=.70,label='Cumulative fraction',format=PercentFormatter(1,decimals=0))
save(fig,'D_l1_cumulative_contribution',{'data':cum})

# Occupancy counts saved from the original parquet aggregation.
hist=read('l1_arm_occupancy_bins')
mat=hist.pivot(index='subfamily',columns='occupancy_bin',values='arms').reindex(index=LABELS,columns=range(5),fill_value=0).fillna(0)
frac=mat.div(mat.sum(axis=1),axis=0)
fig,ax=plt.subplots(figsize=(9,6.1),layout='constrained');left=np.zeros(15)
colors=['#e7edf0','#c3d9e3','#86b4c9','#437e9c','#184660']
for k,label in enumerate(['<10%','10–<25%','25–<50%','50–<75%','75–100%']):
    values=frac[k].to_numpy();ax.barh(np.arange(15),values,left=left,color=colors[k],height=.66,label=label);left+=values
ax.set(yticks=np.arange(15),yticklabels=LABELS,ylim=(14.6,-.6),xlim=(0,1),xlabel='Fraction of arm occurrences',ylabel='L1 subfamily · youngest at top')
ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0));ax.legend(frameon=False,ncol=5,loc='lower center',bbox_to_anchor=(.5,1.005),title='Full arm occupied by the focal L1 subfamily',fontsize=9,handlelength=1.3,columnspacing=1.2)
save(fig,'E_l1_arm_occupancy',{'data':hist,'summary':read('l1_arm_occupancy')})

from plot_l1_validation import plot_l1_validation
plot_l1_validation()
