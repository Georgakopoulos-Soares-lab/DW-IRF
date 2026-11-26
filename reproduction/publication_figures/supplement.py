"""Supplementary panels for annotations, L1 architecture and ape assemblies."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullLocator
from main import arrow
from style import (
    BLUE, ORANGE, NULL, TEAL, PURPLE, RED, INK, LIGHT, PALE, WHITE, SPECIES, SPECIES_NAMES,
    SHORT_SPECIES, CONTROL, TE, ENRICH, SUBSTRATE, fig, ax, label, title,
    clean, guide, points, estimate, folds, data, read,
)

def repeat_annotations(w,h,p,family=False):
    filename='repeat_family_enrichment_selected.plotted_data.tsv' if family else 'repeat_class_enrichment.plotted_data.tsv'
    c=read(p,ENRICH/filename).sort_values('fold_enrichment')
    f=fig(w,h)
    l=36 if family else 30
    title(f,l,4,'Selected RepeatMasker families' if family else 'RepeatMasker classes')
    a=ax(f,l,16,w-l-10,h-30)
    y=np.arange(len(c))
    guide(a,1)
    a.hlines(y,2**c.null_p025_log2_enrichment,2**c.null_p975_log2_enrichment,
             color=NULL,lw=1.15)
    col=[TEAL if 'Satellite' in s else BLUE for s in c.label]
    for i,value,color in zip(y,c.fold_enrichment,col):
        points(a,value,i,color,13)
        if family and c.label.iloc[i]=='LINE / L1':
            a.text(value*1.07,i,f'{value:.2f}×',va='center',fontsize=6.6,color=BLUE,weight='bold')
    a.set(yticks=y,yticklabels=c.label,ylim=(-.5,len(c)-.45),xlabel='Enrichment in merged IR-arm bases')
    ticks=[.0625,.125,.25,.5,1,2,4,8] if family else [.125,.25,.5,1,2,4,8]
    folds(a,ticks)
    a.set_xlim(.059 if family else .105,8.2)
    if family:
        a.set_xticklabels(['1/16×','1/8×','1/4×','1/2×','1×','2×','4×','8×'])
    else:
        a.set_xticklabels(['1/8×','1/4×','1/2×','1×','2×','4×','8×'])
    clean(a)
    label(f,l,10,'● Observed enrichment',fontsize=6.5,color=BLUE)
    label(f,l+37,10,'— Central 95% of shifted null',fontsize=6.5,color=NULL)
    return f

def substrate_geometry(w,h):
    p='S2b'
    before=data(p,'ir_context','substrate_geometry.tsv')
    after=read(p,SUBSTRATE/'locus80_representative_calls/primary_class_t50.geometry_medians_bootstrap.tsv')
    comp=data(p,'ir_context','substrate_locus_sensitivity.tsv')
    names=['Composite repeat','Same-subfamily TE-dominated','Satellite-dominated']
    shorts=['Repeat-rich composite','Same-subfamily TE','CenSat dominated']
    if not set(names).issubset(before.primary_class):
        names[-1]=next(x for x in before.primary_class.unique() if 'satellite' in x.lower())
    f=fig(w,h)
    title(f,7,3,'Geometry of the three dominant substrate classes')
    label(f,w-4,3,'● Catalogue   ■ Cluster representatives',fontsize=6.15,color=NULL,ha='right')
    for i,(data_key,display,scale,ticks,lims) in enumerate([
        ('spacer_len','Median spacer (Mb)',1e6,[1,5,20,50],(1,80)),
        ('identity','Median arm identity (%)',1,[75,85,95],(72,98)),
        ('fraction','Share of calls (%)',.01,[0,25,50,75],(0,85)),
    ]):
        xx=[36,90,142][i]
        a=ax(f,xx,13,[43,42,33][i],h-24)
        for j,name in enumerate(names):
            yy=2-j
            if data_key=='fraction':
                r=comp.loc[comp.primary_class.eq(name)].iloc[0]
                vals=[r.primary_fraction/scale,r.locus80_fraction/scale]
            else:
                vals=[]
                for table in (before,after):
                    row=table[(table.primary_class==name)&(table.metric==data_key)].iloc[0]
                    vals.append(row['median']/scale)
            a.plot(vals,[yy+.13,yy-.13],color=LIGHT,lw=.85)
            points(a,vals[0],yy+.13,BLUE,11)
            points(a,vals[1],yy-.13,TEAL,9,marker='s')
        if i==0:
            a.set_xscale('log')
            a.xaxis.set_minor_locator(NullLocator())
        a.set(xlim=lims,ylim=(-.43,2.46),xticks=ticks,xticklabels=ticks,
              yticks=[2,1,0],yticklabels=shorts if i==0 else [],xlabel=display)
        a.xaxis.label.set_fontsize(6.6)
        clean(a)
    return f

def l1_curves(w,h,p,i):
    c=read(p,TE/'l1_cumulative_contribution.tsv')
    a5=c[(c.subfamily=='L1HS')&(c.max_arm_length==5000)].iloc[0]
    assert round(a5.cumulative_arm_fraction*100)==90 and round(a5.cumulative_unique_base_fraction*100)==54
    metric,head=[
        ('cumulative_arm_fraction','Arm occurrences'),
        ('cumulative_summed_base_fraction','Summed arm length'),
        ('cumulative_unique_base_fraction','Unique genomic coverage'),
    ][i]
    f=fig(w,h)
    x=11 if i==0 else 6
    a=ax(f,x,16,w-x-4,h-31)
    title(f,7,4,head)
    for name,m in c.groupby('subfamily',sort=False):
        m=m.sort_values('max_arm_length')
        color={'L1HS':BLUE,'L1PA4':ORANGE}.get(name,NULL)
        a.plot(m.max_arm_length/1e3,100*m[metric],'-o' if name in ['L1HS','L1PA4'] else '-',
               color=color,alpha=.28 if color==NULL else 1,ms=2.35,lw=.6 if color==NULL else 1.3,
               zorder=3 if color!=NULL else 1)
    if i in (0,2):
        guide(a,5)
        value=100*a5[metric]
        a.annotate(f'{value:.0f}%',(5,value),(5,-10 if i==0 else 4),
                   textcoords='offset points',color=BLUE,fontsize=7,weight='bold')
    a.set(xscale='log',xlim=(.88,2300),ylim=(-2,105),xticks=[1,5,20,100,500,2000],
          xticklabels=['1','5','20','100','500','2,000'],
          yticks=np.arange(0,101,25),ylabel='Cumulative fraction (%)' if i==0 else None)
    a.xaxis.set_minor_locator(NullLocator())
    a.tick_params(axis='y',labelleft=i==0)
    a.grid(axis='y',color=PALE,lw=.7)
    clean(a,left=i==0)
    a.set_xlabel('Maximum full arm length (kb)',fontsize=6.25)
    return f

def l1_composition(w,h):
    p='S3d'
    c=read(p,TE/'l1_cumulative_contribution.tsv')
    r=c[c.subfamily.eq('L1PA4')].sort_values('max_arm_length').iloc[-1]
    covered=r.unique_arm_bp/1e6
    fraction=r.unique_focal_bp/r.unique_arm_bp
    assert round(covered,1)==48.4 and round(fraction*100,1)==36.5
    f=fig(w,h)
    title(f,6,3,'L1 sequence within a larger arm union')
    for x,col,legend in [(w-68,BLUE,'● L1HS'),(w-51,ORANGE,'● L1PA4'),(w-33,NULL,'— Other L1 subfamilies')]:
        label(f,x,3,legend,color=col,fontsize=6.05)
    a=ax(f,8,13,64,h-20)
    a.set(xlim=(0,10),ylim=(0,2))
    a.axis('off')
    a.text(0,1.90,'Conceptual IR arms',fontsize=6.25,color=NULL,va='top')
    arrow(a,.05,3.91,1.05,BLUE,.28,.23,alpha=.76)
    arrow(a,9.8,5.94,1.05,ORANGE,.28,.23,alpha=.76)
    a.add_patch(Rectangle((.85,.89),1.38,.32,color=INK,lw=0,zorder=4))
    a.add_patch(Rectangle((7.63,.89),1.38,.32,color=INK,lw=0,zorder=4))
    a.text(4.94,.83,'Focal L1 sequence',ha='center',va='top',fontsize=6.25,color=INK)
    b=ax(f,81,12,w-87,h-17)
    b.set(xlim=(0,covered*1.04),ylim=(0,2))
    b.axis('off')
    b.barh([.98],[covered],height=.34,color=LIGHT)
    b.barh([.98],[r.unique_focal_bp/1e6],height=.34,color=INK)
    b.text(0,1.83,f'L1PA4-associated unique arm sequence · {covered:.1f} Mb',fontsize=7,va='top')
    b.text(r.unique_focal_bp/2e6,.98,f'{fraction*100:.1f}%',color=WHITE,weight='bold',
           fontsize=6.8,ha='center',va='center')
    b.text(0,.63,'Focal L1PA4 sequence',fontsize=6,color=INK,va='top')
    b.text(covered,.63,'Other sequence in associated arms',fontsize=6,color=NULL,ha='right',va='top')
    return f

def ape_chromosomes(w,h):
    p='S4a'
    c=data(p,'primate_comparison','chromosome_arm_coverage.tsv')
    f=fig(w,h)
    title(f,33,3,'Coverage along each assembly’s native chromosome order')
    a=ax(f,33,15,w-49,h-24)
    cm=LinearSegmentedColormap.from_list('apeCoverage',[PALE,'#92b9c5',BLUE])
    norm=lambda p:cm(min(p/100,1))
    n=0
    for i,sp in enumerate(SPECIES):
        rows=c[c.species.eq(sp)]
        n=max(n,len(rows))
        for j,row in enumerate(rows.itertuples()):
            p=row.arm_coverage_percent
            a.add_patch(Rectangle((j-.445, i-.35),.89,.7,color=norm(p),lw=0))
            name=str(row.chromosome).split('_',1)[0].removeprefix('chr')
            a.text(j,i,name,va='center',ha='center',fontsize=5.1,color=WHITE if p>49 else INK)
    a.set(xlim=(-.5,n-.5),ylim=(6.5,-.5),xticks=[],yticks=range(7),yticklabels=SPECIES_NAMES)
    a.spines['bottom'].set_visible(False)
    clean(a)
    cbax=ax(f,w-11,15,2.2,h-25)
    import matplotlib
    m=matplotlib.cm.ScalarMappable(cmap=cm,norm=matplotlib.colors.Normalize(0,100))
    cb=f.colorbar(m,cax=cbax,ticks=[0,50,100])
    cb.ax.set_yticklabels(['0%','50%','100%'],fontsize=5.7)
    cb.outline.set_visible(False)
    label(f,33,h-4,'Percent of native chromosome bases in merged IR arms',fontsize=6.3,color=NULL)
    return f

def ape_lengths(w,h):
    p='S4b'
    c=read(p,CONTROL/'primate_distribution_histograms.tsv')
    f=fig(w,h)
    title(f,27,3,'Arm and spacer length distributions')
    label(f,w-4,3,'Color is the fraction of calls in each bin',fontsize=6.25,color=NULL,ha='right')
    cm=LinearSegmentedColormap.from_list('apeFraction',[WHITE,'#86b1bd',BLUE])
    m=None
    for i,(metric,head,ticks) in enumerate([
        ('mean_arm_bp','Mean arm length',[1e3,1e4,1e5,1e6]),
        ('spacer_bp','Spacer length',[0,10,1e3,1e5,1e7]),
    ]):
        d=c[c.metric.eq(metric)]
        z=d.pivot(index='species',columns='bin',values='fraction_calls').loc[SPECIES]
        first=d[d.species.eq(SPECIES[0])].sort_values('bin')
        edges=np.r_[first.bin_low.to_numpy(),first.bin_high.iloc[-1]]
        assert z.shape[1]==len(edges)-1
        x=np.log10(1+edges)
        nonzero=np.where(z.to_numpy().sum(axis=0)>0)[0]
        a=ax(f,[29,102][i],17,[68,60][i],h-31)
        m=a.pcolormesh(x,np.arange(8)-.5,z.to_numpy()*100,cmap=cm,
                       norm=PowerNorm(.48,vmin=0,vmax=22),shading='flat',rasterized=True)
        a.set(ylim=(6.5,-.5), xlim=(x[nonzero[0]],x[nonzero[-1]+1]),
              xticks=np.log10(np.array(ticks)+1),
              xticklabels=(['1 kb','10 kb','100 kb','1 Mb'] if i==0 else ['0','10 bp','1 kb','100 kb','10 Mb']),
              yticks=np.arange(7),yticklabels=SPECIES_NAMES if i==0 else [])
        clean(a)
        label(f,[29,102][i],11,head,weight='bold',fontsize=6.8)
    cbax=ax(f,w-12,17,2.2,h-33)
    cb=f.colorbar(m,cax=cbax,ticks=[0,5,10,20])
    cb.ax.set_yticklabels(['0%','5%','10%','20%'],fontsize=5.6)
    cb.outline.set_visible(False)
    return f
