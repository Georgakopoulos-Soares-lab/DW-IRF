"""Build the inverted-repeat and mirror-repeat comparison inset."""
import json

from matplotlib.ticker import FuncFormatter, NullLocator
import numpy as np

from shared.style import (
    BLUE, CHR, ORANGE, PAPER, ROOT, SOURCES, WHITE,
    ax, clean, data, fig, points, title,
)


def mirrors(w,h):
    p='2c'
    q=data(p,'ir_coverage','mirror_by_chrom.tsv')
    path=PAPER / 'mirror_repeats/data/certified_statistics.json'
    SOURCES[p].add(str(path.relative_to(ROOT)))
    s=json.loads(path.read_text())
    vals=np.array([s['IR_arm_union_bp'],s['mirror_arm_union_bp']])/1e6
    f=fig(w,h)
    title(f,9,3,'Inverted vs mirror')
    a=ax(f,12,13,w-16,19)
    a.barh([1,0],vals-.5,left=.5,color=[BLUE,ORANGE],height=.42)
    a.set(xscale='log',xlim=(.5,720),yticks=[1,0],yticklabels=['IR','MR'],xticks=[1,10,100],xlabel='Arm union (Mb)')
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
    a.xaxis.set_minor_locator(NullLocator())
    a.text(vals[0]*.91,1,f'{vals[0]:.1f}',color=WHITE,ha='right',va='center',fontsize=6.4)
    a.text(vals[1]*1.18,0,f'{vals[1]:.2f}',va='center',fontsize=6.4,color=ORANGE)
    clean(a)
    b=ax(f,7,43,w-10,h-50)
    r=q.set_index('chrom').loc[CHR]
    points(b,range(len(r)),r.arm_union_pct_chrom,ORANGE,6)
    b.set(xticks=[0,8,16,23],xticklabels=['1','9','17','Y'],ylim=(0,.17),yticks=[0,.10])
    b.set_ylabel('MR (%)',fontsize=6,labelpad=1)
    b.tick_params(labelsize=5.5)
    clean(b,left=True)
    return f
