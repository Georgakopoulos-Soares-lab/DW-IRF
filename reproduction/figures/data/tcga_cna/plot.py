#!/usr/bin/env python3
"""Fixed observed CNA statistics; full circular null; CIs on ratios only."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE,CHROMS,GRAY,ORANGE,RED,read,require_finite,save,plt,BREAKPOINT_CATEGORY_METRICS,BREAKPOINT_CATEGORY_TICKLABELS,BREAKPOINT_CATEGORY_NOTE,plot_breakpoint_category_enrichment
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parent
DATA,OUT=ROOT/'data',ROOT/'plots'
LENGTHS=['lt_100kb','100kb_1Mb','1Mb_10Mb','10Mb_50Mb','gt_50Mb']
BOUNDARIES=['left_outer','left_inner','right_inner','right_outer']
COLORS=[BLUE,ORANGE,RED,'#3A923A']
NULL_DRAWS=None

def null_values(metric,percent=False):
    values=NULL_DRAWS.loc[NULL_DRAWS.metric==metric,'null_value'].to_numpy(dtype=float)
    assert len(values)==1000 and np.isfinite(values).all(),metric
    return values*(100 if percent else 1)

def null_bar(ax,x,metric,low,high,width=.32,percent=False):
    values=null_values(metric,percent)
    ax.bar([x],[values.mean()],width=width,color=ORANGE)
    whiskers(ax,[x],[low],[high])
    return max(values.mean(),high) if np.isfinite(high) else values.mean()

def primary(name):
    f=read(DATA/name)
    return f[(f.cna_type=='all') & (f.length_stratum=='all_lengths') & (f.null_model=='circular_shift_null')]

def whiskers(ax,x,low,high,color=GRAY):
    x,low,high=np.broadcast_arrays(np.asarray(x,dtype=float),np.asarray(low,dtype=float),np.asarray(high,dtype=float))
    valid=np.isfinite(x)&np.isfinite(low)&np.isfinite(high)
    if np.any(low[valid]>high[valid]):raise ValueError('CNA interval has reversed endpoints')
    if not valid.any():return
    x,low,high=x[valid],low[valid],high[valid]
    ax.vlines(x,low,high,color=color,linewidth=1,zorder=4)
    ax.plot(x,low,'_',color=color,markersize=5,zorder=4)
    ax.plot(x,high,'_',color=color,markersize=5,zorder=4)

def finish(fig,stem,ratio=False,categories=False):
    note=('Whiskers: 95% patient-bootstrap CI for enrichment, conditional on the fixed circular-null mean.' if ratio else
          'Blue: observed point values. Orange: circular-null means; whiskers: central 95% range of 1,000 shifts.')
    fig.text(.5,.008,note,ha='center',fontsize=7)
    if categories:fig.text(.5,.045,BREAKPOINT_CATEGORY_NOTE,ha='center',fontsize=7)
    save(fig,OUT,stem,layout_rect=(0,.085 if categories else .05,1,.96 if fig._suptitle else 1))

def ratio_plot(part,stem,title,labels,color=BLUE,rotation=0):
    x=np.arange(len(part));fig,ax=plt.subplots(figsize=(10.5 if len(part)>8 else 8,4.6))
    ax.bar(x,part.observed_to_expected_ratio,color=color)
    whiskers(ax,x,part.ratio_ci95_low,part.ratio_ci95_high)
    ax.axhline(1,color=GRAY,linewidth=.8)
    ax.set(title=title,ylabel='Observed / circular null',xticks=x,xticklabels=labels)
    ax.tick_params(axis='x',rotation=rotation)
    finish(fig,stem,True)

def full_null_distributions():
    rows={}
    for name in ['breakpoint_genomewide.tsv','single_genomewide.tsv','paired_genomewide.tsv','homology_genomewide.tsv']:
        for r in primary(name).itertuples(index=False):rows[r.metric]=r
    category_rows=read(DATA/'breakpoint_categories.tsv')
    for r in category_rows.itertuples(index=False):rows[r.metric]=r
    panels=[('any_arm_breakpoint','Any IR, any arm'),('exactly_one_breakpoint_in_arm','Exactly one breakpoint in an arm'),('both_breakpoints_in_arms','Both breakpoints in arms (inclusive)'),('both_breakpoints_in_arms_without_same_ir_pair','Both in arms, no same-IR pair'),('same_ir_paired_arm_breakpoint','Same IR, opposite arms'),('median_d_homology','Median homologous offset'),('fraction_d_le_0.05','Paired events with d ≤ 0.05'),('fraction_d_le_0.10','Paired events with d ≤ 0.10'),('fraction_d_le_0.20','Paired events with d ≤ 0.20')]
    fig,axes=plt.subplots(3,3,figsize=(12,9))
    for ax,(metric,title) in zip(axes.flat,panels):
        r=rows[metric];percent=metric!='median_d_homology';scale=100 if percent else 1
        values=null_values(metric,percent);lo,hi=np.quantile(values,[.025,.975])
        observed=(r.observed_value if hasattr(r,'observed_value') else r.observed_fraction)*scale
        ax.hist(values,bins=30 if np.ptp(values)>1e-12 else [values[0]-.0005,values[0]+.0005],color=ORANGE,alpha=.8)
        ax.axvline(lo,color=GRAY,lw=1,ls='--');ax.axvline(hi,color=GRAY,lw=1,ls='--')
        ax.axvline(values.mean(),color=ORANGE,lw=1.2)
        ax.text(.03,.95,f'Observed: {observed:.4f}'+('%' if percent else ''),transform=ax.transAxes,va='top',fontsize=8,color=BLUE,bbox=dict(facecolor='white',edgecolor='none',alpha=.85))
        ax.set_title(title,fontsize=10);ax.set_xlabel('Null statistic (%)' if percent else 'Null median d',fontsize=9);ax.set_ylabel('Circular shifts',fontsize=9);ax.tick_params(labelsize=8);ax.ticklabel_format(axis='x',style='plain',useOffset=False)
        ax.text(.5,-.30,f'95% null interval: {lo:.4f}–{hi:.4f}',transform=ax.transAxes,ha='center',fontsize=8)
    fig.suptitle('Full CNA circular-shift null distributions — 1,000 shifts per metric',fontsize=14)
    fig.text(.5,.01,'Axes are zoomed to each null distribution. Dashed lines: 2.5th/97.5th percentiles. Blue text: observed point value, without a CI.',ha='center',fontsize=8)
    save(fig,OUT,'primary_null_distributions',layout_rect=(0,.04,1,.95))

def main():
    global NULL_DRAWS
    NULL_DRAWS=read(DATA/'primary_circular_null_draws.tsv')
    categories=read(DATA/'breakpoint_categories.tsv').set_index('metric').loc[BREAKPOINT_CATEGORY_METRICS]
    new_draws=read(DATA/'breakpoint_categories_null_draws.tsv')
    import pandas as pd
    NULL_DRAWS=pd.concat([NULL_DRAWS,new_draws[new_draws.metric.eq(BREAKPOINT_CATEGORY_METRICS[1])]],ignore_index=True)
    assert set(NULL_DRAWS.null_model)=={'circular_shift_null'}
    rows=list(zip(BREAKPOINT_CATEGORY_TICKLABELS,[categories.loc[k] for k in BREAKPOINT_CATEGORY_METRICS]))
    require_finite(categories.reset_index(),['observed_value','null_mean','null_p2_5','null_p97_5'],'CNA event categories')
    fig,ax=plt.subplots(figsize=(8.4,5.3));x=np.arange(3);width=.36
    bars=ax.bar(x-width/2,[r.observed_value*100 for _,r in rows],width,color=BLUE,label='Observed')
    for i,bar in enumerate(bars):
        r=rows[i][1]
        high=null_bar(ax,x[i]+width/2,r.name,r.null_p2_5*100,r.null_p97_5*100,width,True)
        ax.annotate(f'{r.observed_event_count:,.0f}',(bar.get_x()+bar.get_width()/2,r.observed_value*100),xytext=(0,4),textcoords='offset points',ha='center',fontsize=7)
        ax.annotate(f'{r.null_mean*r.observed_total_count:,.0f}',(x[i]+width/2,high),xytext=(0,4),textcoords='offset points',ha='center',fontsize=7)
    ax.set(title='CNA breakpoint overlap with IR arms',ylabel='CNA events (%)',xticks=x,xticklabels=[l for l,r in rows],ylim=(0,max(r.observed_value*100 for _,r in rows)*1.2))
    ax.tick_params(axis='x',labelsize=10)
    # The paired category is <1%; retain its scale but make its interval legible.
    r=rows[2][1];zoom=ax.inset_axes([.67,.23,.30,.38])
    zoom.bar([0],[r.observed_value*100],color=BLUE,width=.65)
    null_bar(zoom,1,r.name,r.null_p2_5*100,r.null_p97_5*100,.65,True)
    zoom.set(xticks=[0,1],xticklabels=['Observed','Null'],ylim=(0,r.observed_value*100*1.2))
    zoom.set_title('Same IR, opposite arms (zoom)',fontsize=8)
    zoom.set_ylabel('CNA events (%)',fontsize=8)
    zoom.tick_params(labelsize=8)
    ax.legend(handles=[bars[0],plt.Rectangle((0,0),1,1,color=ORANGE)],labels=['Observed','Circular-null mean'],fontsize=10);finish(fig,'breakpoint_categories',categories=True)
    plot_breakpoint_category_enrichment(DATA,OUT,'TCGA CNA breakpoint-category enrichment')
    paired=read(DATA/'paired_genomewide.tsv')
    paired=paired[(paired.cna_type=='all') & (paired.null_model=='circular_shift_null') & paired.length_stratum.isin(LENGTHS)].set_index('length_stratum').reindex(LENGTHS)
    ratio_plot(paired,'paired_by_length','Same-IR paired breakpoints across CNA length classes',LENGTHS,rotation=25)

    hom=primary('homology_genomewide.tsv').set_index('metric')
    metrics=['fraction_d_le_0.05','fraction_d_le_0.10','fraction_d_le_0.20']
    require_finite(hom.loc[['median_d_homology']+metrics].reset_index(),['observed_value','null_mean','null_p2_5','null_p97_5'],'CNA circular homology intervals')
    fig,axes=plt.subplots(1,2,figsize=(9.4,4.8),gridspec_kw={'width_ratios':[.85,2.15]})
    median=hom.loc['median_d_homology'];values=[median.observed_value,median.null_mean]
    high=[median.observed_value,null_values('median_d_homology').max()]
    bars=axes[0].bar([0],[median.observed_value],color=BLUE)
    null_bar(axes[0],1,'median_d_homology',median.null_p2_5,median.null_p97_5,.6)
    axes[0].set(ylabel='Normalized offset d',xticks=[0,1],xticklabels=['Observed','Circular'],title='Median d')
    axes[0].set_ylim(0,max(high)*1.25+.01)
    axes[0].tick_params(axis='x',rotation=20)
    for i,value in enumerate(values):axes[0].text(i,high[i]+.01,f'{value:.3f}',ha='center',fontsize=7)
    x=np.arange(3);width=.36
    bars=axes[1].bar(x-width/2,hom.loc[metrics,'observed_value']*100,width,color=BLUE,label='Observed')
    for i,metric in enumerate(metrics):
        r=hom.loc[metric];high=null_bar(axes[1],x[i]+width/2,metric,r.null_p2_5*100,r.null_p97_5*100,width,True)
        axes[1].text(x[i]-width/2,r.observed_value*100+1.2,f'{r.observed_value*100:.1f}',ha='center',fontsize=7)
        axes[1].text(x[i]+width/2,high+1.2,f'{r.null_mean*100:.1f}',ha='center',fontsize=7)
    axes[1].set(ylabel='Same-IR paired CNAs (%)',xticks=x,xticklabels=['d ≤ 0.05','d ≤ 0.10','d ≤ 0.20'],title='Homologous-position correspondence',ylim=(0,108))
    axes[1].legend(handles=[bars[0],plt.Rectangle((0,0),1,1,color=ORANGE)],labels=['Observed','Circular-null mean'],fontsize=8);fig.suptitle('Homologous positioning of paired CNA breakpoints');finish(fig,'homologous_offset')

    boundary=primary('boundary_distance.tsv');distance=['inside_arm','0_1kb','1_10kb','10_50kb','50_100kb']
    fig,ax=plt.subplots(figsize=(8.4,4.8));x=np.arange(5)
    for name,color in zip(BOUNDARIES,COLORS):
        part=boundary[boundary.boundary_type==name].set_index('distance_bin').reindex(distance)
        ax.plot(x,part.observed_to_expected_ratio,'o-',label=name.replace('_',' '),color=color);whiskers(ax,x,part.ratio_ci95_low,part.ratio_ci95_high,color)
    ax.axhline(1,color=GRAY,linewidth=.8)
    ax.set(title='Breakpoint enrichment around IR-arm boundaries',ylabel='Observed / circular null',xticks=x,xticklabels=['Inside arm','0–1 kb','1–10 kb','10–50 kb','50–100 kb'])
    ax.legend(ncol=2);finish(fig,'boundary_distance',True)

    labels=[c[3:] for c in CHROMS]
    chrom=primary('paired_by_chrom.tsv');part=chrom[chrom.metric=='same_ir_paired_arm_breakpoint'].set_index('chrom').reindex(CHROMS)
    ratio_plot(part,'paired_by_chrom','Same-IR paired-breakpoint enrichment by chromosome',labels)
    relationships=primary('breakpoint_by_chrom.tsv');x=np.arange(len(CHROMS))
    metrics=[('any_arm_breakpoint','At least one breakpoint'),('exactly_one_breakpoint_in_arm','Exactly one breakpoint'),('both_breakpoints_in_arms','Both breakpoints')]
    fig,axes=plt.subplots(3,1,figsize=(10.6,8.3),sharex=True)
    for ax,(metric,title) in zip(axes,metrics):
        part=relationships[relationships.metric==metric].set_index('chrom').reindex(CHROMS)
        ax.bar(x,part.observed_to_expected_ratio,color=BLUE);whiskers(ax,x,part.ratio_ci95_low,part.ratio_ci95_high)
        ax.axhline(1,color=GRAY,linewidth=.8);ax.set(ylabel='Observed / null',title=title)
    axes[-1].set(xlabel='Chromosome',xticks=x,xticklabels=labels);fig.suptitle('CNA breakpoint relationships with IR arms by chromosome');finish(fig,'breakpoint_relationships_by_chrom',True)
    boundary=primary('boundary_distance_by_chrom.tsv');boundary=boundary[boundary.distance_bin=='inside_arm']
    fig,ax=plt.subplots(figsize=(10.6,4.9))
    for name,color in zip(BOUNDARIES,COLORS):
        part=boundary[boundary.boundary_type==name].set_index('chrom').reindex(CHROMS)
        ax.plot(x,part.observed_to_expected_ratio,'o-',color=color,label=name.replace('_',' '),markersize=3);whiskers(ax,x,part.ratio_ci95_low,part.ratio_ci95_high,color)
    ax.axhline(1,color=GRAY,linewidth=.8)
    ax.set(title='Breakpoint enrichment within IR arms by chromosome',ylabel='Observed / circular null',xlabel='Chromosome',xticks=x,xticklabels=labels)
    ax.legend(ncol=2);finish(fig,'boundary_inside_arm_by_chrom',True)
    hom=primary('homology_by_chrom.tsv');part=hom[hom.metric=='fraction_d_le_0.10'].set_index('chrom').reindex(CHROMS)
    ratio_plot(part,'homologous_offset_d010_by_chrom','Homologous-position enrichment by chromosome',labels)
    full_null_distributions()

if __name__=='__main__':main()
