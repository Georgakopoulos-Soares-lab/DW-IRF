"""Plot corrected Figure F only, using the audited sampling estimand and bounds."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from common import EXP


def plot_l1_validation():
    classes = pd.read_csv(EXP/'results/l1_sequence_class_summary.tsv', sep='\t')
    diagnostics = pd.read_csv(EXP/'results/l1_weight_diagnostics.tsv', sep='\t')
    estimates = pd.read_csv(EXP/'results/l1_recomputed_estimates.tsv', sep='\t')
    ages = ['Recent HS/PA2–6', 'Older PA7–16']
    category_order = ['L1-dominated', 'mixed', 'incidental', 'unresolved']
    colors = ['#286480', '#8db2c4', '#a14e36', '#d9dee2']
    ink = '#202e38'
    plt.rcParams.update({
        'font.family':'DejaVu Sans', 'font.size':10, 'text.color':ink,
        'axes.labelcolor':ink, 'axes.spines.top':False, 'axes.spines.right':False,
        'axes.spines.left':False, 'axes.edgecolor':'#bac5cc',
        'xtick.major.size':0, 'ytick.major.size':0, 'pdf.fonttype':42,
    })
    fig, ax = plt.subplots(figsize=(10.8, 5.05))
    fig.subplots_adjust(left=.19, right=.98, top=.74, bottom=.21)
    y = np.array([0., 1.55])
    left = np.zeros(2)
    for category, color in zip(category_order, colors):
        data = classes[classes.sequence_substrate_class.eq(category)].set_index('age_group').loc[ages]
        values = data.design_weighted_fraction.to_numpy()
        ax.barh(y, values, left=left, height=.43, color=color)
        for i, value in enumerate(values):
            if value >= .06:
                ax.text(left[i]+value/2,y[i],f'{value:.0%}',ha='center',va='center',
                        color=ink if category in ['mixed','unresolved'] else 'white')
        left += values
    for i, age in enumerate(ages):
        estimate = estimates[estimates.comparison.eq(age)].iloc[0]
        diagnostic = diagnostics[diagnostics.age_group.eq(age)].iloc[0]
        row = y[i]+.37
        ax.hlines(row,estimate.ci_low,estimate.ci_high,color=ink,linewidth=1.6)
        ax.vlines([estimate.ci_low,estimate.ci_high],row-.055,row+.055,color=ink,linewidth=1.3)
        ax.text(0,y[i]+.65,
                f'Raw {int(estimate.raw_positive)}/{int(estimate.sample_n)} ({estimate.raw_fraction:.1%})'
                f'   ·   Kish ESS {estimate.kish_ESS:.1f}'
                f'   ·   Frame N {int(diagnostic.population_N):,}',
                color='#576671',fontsize=9,va='center')
    ax.set(yticks=y,yticklabels=[age.replace('–','-') for age in ages],ylim=(2.45,-.42),xlim=(0,1.015),
           xlabel='Frame-weighted fraction of catalogued representative IR pairs')
    ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    handles = [Patch(facecolor=color,label=label) for color,label in zip(colors,
               ['Validated L1-dominated','Validated mixed','Validated incidental','Unresolved'])]
    handles.append(Line2D([0],[0],color=ink,marker='|',label='95% conservative design bound for L1-dominated'))
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.58,.91),ncol=3,
               frameon=False,fontsize=9,columnspacing=1.6,handlelength=1.5)
    fig.text(.19,.96,'Sequence validation in the catalogued IR-pair frame',fontsize=13,weight='bold')
    fig.text(.19,.055,'Stratified sample · Unresolved cases retained · Bounds assume uniform sampling within strata',
             fontsize=8,color='#576671')
    directory = EXP/'figures'
    directory.mkdir(exist_ok=True)
    stem = 'F_l1_sampled_sequence_substrates'
    for extension in ['pdf','png']:
        fig.savefig(directory/f'{stem}.{extension}',dpi=320,facecolor='white',bbox_inches='tight')
    classes.to_csv(directory/f'{stem}.data.source.tsv',sep='\t',index=False,na_rep='NA')
    diagnostics.to_csv(directory/f'{stem}.diagnostics.source.tsv',sep='\t',index=False,na_rep='NA')
    estimates.to_csv(directory/f'{stem}.estimates.source.tsv',sep='\t',index=False,na_rep='NA')
    plt.close(fig)


if __name__ == '__main__':
    plot_l1_validation()
