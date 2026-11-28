"""Publication panels for the same-gene phyloP analysis."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[2] / 'figures/data'))
from plot_common import plt,setup,save,BLUE,ORANGE,GREEN,GRAY,NEAR_BLACK
HERE=Path(__file__).resolve().parent
LABELS={'same_gene':'Same gene','same_intron':'Same intron','strict_nonexonic':'Strict non-exonic'}
COLORS={'same_gene':BLUE,'same_intron':ORANGE,'strict_nonexonic':GREEN}
def plot_cohort_means(d,t):
    """Absolute arm/spacer means, giving each eligible IR equal weight."""
    part=t[np.isclose(t.coverage_threshold,.5)].set_index('cohort').loc[list(LABELS)]
    eligible=d[(d[['left_coverage','right_coverage','spacer_coverage']]>=.5).all(axis=1)]
    rows=[]
    for cohort,label in LABELS.items():
        loci=eligible if cohort=='same_gene' else eligible[eligible[cohort]]
        assert len(loci)==int(part.loc[cohort,'n_irs'])
        for region,column in [('IR arms','arm_mean'),('Spacer','spacer_mean')]:
            values=loci[column].to_numpy();assert np.isfinite(values).all()
            value=float(part.loc[cohort,'mean_arm_phyloP' if region=='IR arms' else 'mean_spacer_phyloP'])
            assert np.isclose(value,values.mean(),rtol=0,atol=1e-12)
            rows.append(dict(cohort=cohort,cohort_label=label,region=region,coverage_threshold=.5,n_irs=len(loci),mean_phyloP=value,weighting='equal weight per IR; arm mean weighted by scored bases across both arms'))
    source=pd.DataFrame(rows)
    source.to_csv(HERE/'data/arm_vs_spacer_by_cohort.tsv',sep='\t',index=False)
    source.to_csv(HERE/'plots/arm_vs_spacer_by_cohort.source.tsv',sep='\t',index=False)
    fig,ax=plt.subplots(figsize=(8.5,5.2));x=np.arange(3);width=.31
    for offset,region,color in [(-.5,'IR arms',BLUE),(.5,'Spacer',ORANGE)]:
        means=source[source.region==region].mean_phyloP.to_numpy();positions=x+offset*width
        ax.bar(positions,means,width=width,color=color,label=region,zorder=2)
        for xi,value in zip(positions,means):ax.text(xi,value+.002,f'{value:.4f}',ha='center',va='bottom',fontsize=11)
    labels=[f'{label}\n(n = {int(part.loc[cohort,"n_irs"]):,} IRs)' for cohort,label in LABELS.items()]
    ax.set(xticks=x,xticklabels=labels,ylabel='Mean 17-way primate phyloP',ylim=(0,source.mean_phyloP.max()*1.25))
    ax.legend(ncol=2,loc='upper right',fontsize=11)
    fig.text(.5,.025,'Each IR has equal weight; ≥50% scored coverage in each arm and spacer.\nCohorts overlap; missing scores are excluded.',ha='center',fontsize=10,linespacing=1.5)
    save(fig,HERE/'plots','arm_vs_spacer_by_cohort',layout_rect=(0,.10,1,1))

def main(cohort_means_only=False):
    setup();d=pd.read_csv(HERE/'data/locus_scores.tsv.gz',sep='\t');t=pd.read_csv(HERE/'data/paired_tests.tsv',sep='\t')
    plot_cohort_means(d,t)
    if cohort_means_only:return
    p=d[d.passes_coverage_50]
    fig,axes=plt.subplots(1,2,figsize=(10.7,4.7))
    hb=axes[0].hexbin(p.spacer_mean,p.arm_mean,gridsize=65,mincnt=1,bins='log',cmap='Blues',linewidths=0,rasterized=True)
    lo=min(p.spacer_mean.min(),p.arm_mean.min());hi=max(p.spacer_mean.max(),p.arm_mean.max())
    axes[0].plot([lo,hi],[lo,hi],color=GRAY,lw=1,ls='--');axes[0].set(xlabel='Spacer mean phyloP',ylabel='Arm mean phyloP',title=f'Same gene: {len(p):,} IR loci')
    cb=fig.colorbar(hb,ax=axes[0],shrink=.75,pad=.03);cb.set_label('IR loci (log scale)')
    for cohort in LABELS:
        part=p if cohort=='same_gene' else p[p[cohort]]
        values=np.sort(part.delta_phyloP.to_numpy());axes[1].plot(values,np.arange(1,len(values)+1)/len(values),color=COLORS[cohort],label=f'{LABELS[cohort]} (n={len(values):,})')
    axes[1].axvline(0,color=GRAY,lw=1,ls='--');axes[1].set(xlabel='Arm − spacer mean phyloP',ylabel='Cumulative fraction of IR loci',ylim=(0,1),title='Each region has ≥50% scored bases');axes[1].legend(fontsize=10,loc='lower right')
    save(fig,HERE/'plots','arm_vs_spacer')
    fig,ax=plt.subplots(figsize=(9.8,5.1));xx=np.arange(3);width=.23
    for i,cohort in enumerate(LABELS):
        part=t[t.cohort==cohort].sort_values('coverage_threshold');x=xx+(i-1)*width
        values=part.mean_delta.to_numpy();low=part.mean_delta_ci95_low.to_numpy();high=part.mean_delta_ci95_high.to_numpy()
        ax.bar(x,values,width=width*.9,color=COLORS[cohort],label=LABELS[cohort],zorder=2)
        ax.vlines(x,low,high,color=NEAR_BLACK,lw=1.1,zorder=3)
        ax.hlines(low,x-.035,x+.035,color=NEAR_BLACK,lw=1.1,zorder=3);ax.hlines(high,x-.035,x+.035,color=NEAR_BLACK,lw=1.1,zorder=3)
    ax.axhline(0,color=GRAY,lw=1);ax.set(xticks=xx,xticklabels=['≥50%','≥80%','≥90%'],xlabel='Minimum scored-base coverage in each arm and the spacer',ylabel='Mean per-IR difference in phyloP\n(arms − spacer)')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=3,fontsize=10.5);fig.text(.5,.005,'Whiskers: 95% CIs from 10,000 whole-gene-block bootstrap resamples.',ha='center',fontsize=10)
    save(fig,HERE/'plots','coverage_sensitivity',layout_rect=(0,.04,1,1))
    fig,axes=plt.subplots(1,2,figsize=(10.9,4.8))
    for name,label,color in [('left','Left arm',BLUE),('right','Right arm',ORANGE),('spacer','Spacer',GREEN)]:
        values=np.sort(d[name+'_coverage'].dropna());axes[0].plot(values,np.arange(1,len(values)+1)/len(values),label=label,color=color)
    for threshold in [.5,.8,.9]:axes[0].axvline(threshold,color=GRAY,ls=':',lw=.8)
    axes[0].set(xlabel='Fraction of region with a phyloP score',ylabel='Cumulative fraction of same-gene IRs',xlim=(0,1),ylim=(0,1));axes[0].legend(fontsize=10)
    for i,cohort in enumerate(LABELS):
        part=t[t.cohort==cohort].sort_values('coverage_threshold');x=xx+(i-1)*width
        axes[1].bar(x,part.n_irs,width=width*.9,color=COLORS[cohort],label=LABELS[cohort])
        for xi,n in zip(x,part.n_irs):axes[1].text(xi,n,f'{n:,}',rotation=90,va='bottom',ha='center',fontsize=8)
    axes[1].set(xticks=xx,xticklabels=['≥50%','≥80%','≥90%'],xlabel='Coverage required in every region',ylabel='Eligible IR loci');axes[1].set_ylim(0,t.n_irs.max()*1.25);axes[1].legend(fontsize=9,loc='upper right')
    save(fig,HERE/'plots','coverage_and_counts')
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--cohort-means-only',action='store_true',help='Plot absolute arm/spacer means for the three ≥50% coverage cohorts only')
    main(parser.parse_args().cohort_means_only)
