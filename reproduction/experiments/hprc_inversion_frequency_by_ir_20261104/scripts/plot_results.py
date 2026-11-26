"""Carrier distributions with every rare allele shown; all outputs stay here."""
import sys
sys.dont_write_bytecode=True
from settings import *
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter,ScalarFormatter
from scipy.stats import gaussian_kde

COLORS=['#6A717E','#E17D3B','#4F6FAF']
TICKS=['No IR-arm\nassociation','IR-associated,\nnot same-IR paired','Same-IR\npaired arms']

def setup():
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],'font.size':12,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'axes.labelsize':12,'xtick.labelsize':10,'ytick.labelsize':10,'legend.frameon':False,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':300,'savefig.facecolor':'white'})

def save(fig,stem):
    fig.savefig(EXP/f'plots/{stem}.pdf',bbox_inches='tight');fig.savefig(EXP/f'plots/{stem}.png',dpi=300,bbox_inches='tight');plt.close(fig)

def violin(ax,values,x,color,logarithmic=False):
    # KDE is descriptive only; support stays within observed carrier values.
    transformed=np.log10(values) if logarithmic else values
    if np.unique(transformed).size<3:return
    grid=np.linspace(transformed.min(),transformed.max(),300);density=gaussian_kde(transformed)(grid);width=.36*density/density.max()
    y=10**grid if logarithmic else grid
    ax.fill_betweenx(y,x-width,x+width,color=color,alpha=.22,lw=0,zorder=1)

def primary_plot():
    d=pd.read_csv(EXP/'results/inversion_alleles.tsv',sep='\t');summary=pd.read_csv(EXP/'results/category_summary.tsv',sep='\t').set_index('ir_category')
    columns=['allele_id','ir_category','n_carriers','carrier_frequency','inversion_length_bp','n_individual_records','n_exact_breakpoint_pairs','ir_category_concordant']
    d[columns].to_csv(EXP/'plots/inversion_carrier_frequency_by_ir_category.source.tsv',sep='\t',index=False)
    fig,axes=plt.subplots(1,2,figsize=(12.7,5.6));rng=np.random.default_rng(SEED)
    for i,c in enumerate(CATEGORIES):
        part=d[d.ir_category==c].sort_values('allele_id');n=part.n_carriers.to_numpy();jitter=rng.uniform(-.23,.23,len(n));color=COLORS[i]
        for ax,values,logscale in [(axes[0],n/N,False),(axes[1],n,True)]:
            violin(ax,values,i,color,logscale)
            ax.scatter(i+jitter,values,s=10,color=color,alpha=.24,edgecolors='none',rasterized=True,zorder=2)
            ax.boxplot([values],positions=[i],widths=.17,showfliers=False,patch_artist=True,manage_ticks=False,boxprops=dict(facecolor='white',edgecolor='#222222',linewidth=1),medianprops=dict(color='#222222',linewidth=1.5),whiskerprops=dict(color='#222222',linewidth=1),capprops=dict(color='#222222',linewidth=1),zorder=3)
    for ax in axes:
        ax.set_xticks(range(3),[TICKS[i]+f'\n(n = {int(summary.loc[c,"n_inversion_alleles"]):,})' for i,c in enumerate(CATEGORIES)]);ax.set_xlim(-.6,2.6)
    axes[0].set(ylabel='HPRC carrier frequency',ylim=(-.015,1.04),title='A  Carrier frequency');axes[0].yaxis.set_major_formatter(PercentFormatter(1))
    axes[1].set(yscale='log',ylim=(.75,290),ylabel='Number of carriers (log scale)',title='B  Rare alleles resolved')
    ticks=[1,2,5,10,20,50,100,231];axes[1].set_yticks(ticks,[str(t) for t in ticks]);axes[1].minorticks_off()
    fig.text(.5,.025,'One point = one approximate inversion allele; carrier frequency = distinct individuals / 231.\nBoxes: median and IQR; whiskers: 1.5 × IQR. Geometry clustering: 100 bp with ≥90% reciprocal span overlap.',ha='center',fontsize=9.2,linespacing=1.5)
    fig.tight_layout(rect=(0,.115,1,1),w_pad=2)
    save(fig,'inversion_carrier_frequency_by_ir_category')

def sensitivity_plot():
    s=pd.read_csv(EXP/'results/category_summary_all_sensitivities.tsv',sep='\t');order=['exact','tight_25bp','primary_100bp','loose_500bp'];labels=['Exact pairs','25 bp','100 bp\n(primary)','500 bp']
    s=s[s.analysis.isin(order)];s.to_csv(EXP/'plots/clustering_sensitivity.source.tsv',sep='\t',index=False)
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.8));xx=np.arange(4)
    for i,c in enumerate(CATEGORIES):
        part=s[s.ir_category==c].set_index('analysis').loc[order]
        axes[0].plot(xx,part.mean_carrier_frequency,'o-',color=COLORS[i],label=LABELS[c],lw=1.6,markersize=5)
        axes[1].plot(xx,part.fraction_ge_10_carriers,'o-',color=COLORS[i],lw=1.6,markersize=5)
    for ax in axes:ax.set_xticks(xx,labels);ax.set_xlabel('Breakpoint-clustering tolerance');ax.yaxis.set_major_formatter(PercentFormatter(1));ax.set_ylim(bottom=0)
    axes[0].set_ylabel('Mean HPRC carrier frequency');axes[1].set_ylabel('Alleles observed in ≥10 individuals')
    handles,names=axes[0].get_legend_handles_labels();fig.legend(handles,names,loc='upper center',ncol=3,fontsize=9.3)
    fig.text(.5,.015,'All medians are one carrier. Exact-pair grouping is a coordinate-jitter diagnostic; clustered runs use the same 90% span rule.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.055,1,.91),w_pad=2);save(fig,'clustering_sensitivity')

if __name__=='__main__':setup();primary_plot();sensitivity_plot()
