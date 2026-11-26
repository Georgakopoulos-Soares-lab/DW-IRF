"""Main publication panels from retained DW-IRF result tables."""
import json
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrow, Rectangle, Polygon
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
from style import (
    BLUE, ORANGE, NULL, TEAL, PURPLE, RED, INK, LIGHT, PALE, WHITE, CHR, SPECIES,
    SPECIES_NAMES, SHORT_SPECIES, EXP, CONTROL, SOURCES, fig, ax, label, title, clean,
    guide, points, estimate, folds, chrom_ticks, as_percent, data, read,
)

def arrow(a, x1, x2, y, color, width=.12, head=.12, alpha=1):
    a.add_patch(FancyArrow(x1, y, x2-x1, 0, width=width, head_width=width*1.55,
                           head_length=min(head, abs(x2-x1)*.36), length_includes_head=True,
                           lw=0, color=color, alpha=alpha))

def algorithm(w,h):
    panel = '1a'
    SOURCES[panel].add('algorithms/DW-IRF/full_source/irf.3.c')
    SOURCES[panel].add('algorithms/DW-IRF/full_source/align.h')
    f=fig(w,h)
    title(f,6,3,'Seed discovery and repeat extension')
    a=ax(f,7,12,w-13,h-17)
    a.set(xlim=(0,10),ylim=(0,7.5))
    a.axis('off')
    a.plot([.6,9.35],[6.8,6.8], color=NULL, lw=.7)
    arrow(a,1.0,3.7,6.8,BLUE,.27,.28)
    arrow(a,9.1,6.4,6.8,ORANGE,.27,.28)
    a.text(2.35,7.07,'Left arm',ha='center',fontsize=6.6)
    a.text(7.72,7.07,'Right arm',ha='center',fontsize=6.6)
    a.text(5.04,6.55,'Spacer',ha='center',va='top',fontsize=6.4)
    a.text(.05,5.88,'IRF search',weight='bold')
    a.plot([1.2,8.45],[5.40,5.40],lw=2.5,color=LIGHT,solid_capstyle='butt')
    a.plot([8.45],[5.40],marker='|',ms=8,color=INK)
    a.text(4.7,5.1,'All shorter candidate separations',ha='center',va='top',fontsize=6.5)
    a.text(.05,4.35,'DW-IRF search',weight='bold')
    a.plot([1.2,8.45],[3.87,3.87],lw=.65,color=LIGHT)
    a.add_patch(Rectangle((1.55,3.67),2.12,.40,color='#dbe9f1', lw=0))
    a.plot([2.19,3.06,8.45],[3.87]*3,ls='none',marker='|',ms=7,color=BLUE)
    a.annotate('',xy=(2.19,4.22),xytext=(8.45,4.22),arrowprops={'arrowstyle':'<->','lw':.55,'color':NULL})
    a.text(5.34,4.30,'Seed separation D',ha='center',va='bottom',fontsize=6.2)
    a.text(2.62,3.58,'Distance window',ha='center',va='top',fontsize=6.3,color=BLUE)
    a.text(.05,2.80,'Full alignment',weight='bold')
    arrow(a,1.0,3.7,2.34,BLUE,.24,.27)
    arrow(a,9.10,6.4,2.34,ORANGE,.24,.27)
    a.text(5.02,1.84,'Extension can cross the seed window boundaries',ha='center',va='top',fontsize=6.4)
    for x, color in zip([1.20,2.78,4.36],[BLUE,TEAL,PURPLE]):
        a.plot([x,x+1.18],[.97,.97],lw=2.6,color=color,solid_capstyle='butt')
    a.text(.05,.47,'Parallel distance sweeps',weight='bold',fontsize=6.8)
    a.text(5.85,.97,'Reuse accepted repeat anchors',va='center',fontsize=6.1)
    return f

def performance(w,h):
    panel='1b'
    runs=data(panel,'benchmark','runtime.tsv')
    workers=data(panel,'benchmark','parallel.tsv')
    f=fig(w,h)
    title(f,8,3,'Search distance and parallel scaling')
    a=ax(f,12,15,48,40)
    b=ax(f,71,15,w-74,40)
    for method,color,marker in [('IRF original',NULL,'s'),('DW-IRF',BLUE,'o')]:
        group=runs.loc[runs.method.eq(method)].sort_values('max_spacer_kb')
        ok=group[~group.timeout]
        xx=ok.max_spacer_kb.to_numpy()
        slope,intercept=np.polyfit(np.log(xx),np.log(ok.runtime_hours),1)
        name='IRF · 1 process' if method.startswith('IRF') else 'DW-IRF · 8 workers'
        a.plot(xx,ok.runtime_hours,marker=marker,ms=2.7,color=color,label=f'{name}  ({slope:.2f})')
        a.scatter(group[group.timeout].max_spacer_kb,group[group.timeout].runtime_hours,
                  marker='^',facecolors='white',edgecolors=color,s=18,lw=.85,zorder=6)
        r=ok[ok.peak_rss_gb.notna()]
        b.plot(r.max_spacer_kb,r.peak_rss_gb, marker=marker,ms=2.7,color=color)
        censored=group[group.timeout & group.peak_rss_gb.notna()]
        b.scatter(censored.max_spacer_kb,censored.peak_rss_gb,
                  marker='^',facecolors='white',edgecolors=color,s=17,lw=.8,zorder=6)
    guide(a,24,axis='y')
    a.text(46,27,'24 h limit',fontsize=6,color=NULL,va='bottom')
    for x in [a,b]:
        x.set(xlim=(38,420),xticks=[50,150,250,350],xlabel='Maximum search distance (kb)')
        clean(x,left=True)
    a.set(yscale='log', ylim=(.065,46), ylabel='Wall time (h)')
    a.set_yticks([.1,1,10,24],[.1,1,10,24])
    a.yaxis.set_minor_locator(NullLocator())
    a.annotate('1.91 h', (400,1.91), (-5,5),textcoords='offset points',ha='right',color=BLUE,fontsize=6.5)
    hnd,leg=a.get_legend_handles_labels()
    f.legend(hnd,leg,ncol=2,loc='upper left',bbox_to_anchor=(.105,.90),
             borderaxespad=0,handlelength=1.45,columnspacing=1,fontsize=5.9)
    b.set(ylabel='Peak RSS (GB)')
    title(f,8,65,'Worker scaling at 200 kb')
    speed=workers.iloc[-1]
    label(f,w-4,65,f'{speed.speedup:.2f}× speedup · {speed.efficiency*100:.1f}% efficiency',
          fontsize=6.6,ha='right',color=BLUE)
    c=ax(f,12,75,48,h-87)
    d=ax(f,71,75,w-74,h-87)
    for x,y,column,col in [(c,'Wall time (h)','runtime_hours',BLUE),(d,'Peak RSS (GB)','peak_rss_gb',TEAL)]:
        x.plot(workers.workers,workers[column],'-o',ms=2.7,color=col)
        x.set(xticks=[1,2,4,8],xlabel='Workers',ylabel=y,xlim=(.7,8.3))
        clean(x,left=True)
    return f

def curated(w,h):
    panel='1c'
    hg=data(panel,'curated_chry','curated_ir_hg38_recovery.tsv').set_index('official_ir_id')
    t2t=data(panel,'curated_chry','curated_ir_recovery.tsv').set_index('official_ir_id')
    p1=data(panel,'curated_chry','hprc_p1_orientation_support.tsv').set_index('support_class')
    SOURCES[panel].update(['paper_data/curated_chry/summary.md','paper_data/validation/data/chry_p1_dnadiff.tsv'])
    order=['P1','P2','P3','P4','P5','P6','P7','P8','IR1','IR2','IR3','IR4']
    x0=hg.loc[order,'top_ir_union_coverage_mean_arm_pct'].to_numpy()
    x1=t2t.loc[order,['top_ir_union_coverage_left_arm_pct','top_ir_union_coverage_right_arm_pct']].mean(axis=1).to_numpy()
    proxy=hg.loc[order,'classification'].eq('hg38_sweep_locus_proxy').to_numpy()
    assert proxy.sum()==4 and round(x1[0],1)==14.2
    f=fig(w,h)
    title(f,8,3,'Curated Y-repeat arm recovery')
    a=ax(f,11,16,w-15,53)
    y=np.arange(len(order))
    a.hlines(y[~proxy],x0[~proxy],x1[~proxy],color=LIGHT,lw=.9)
    points(a,x1,y+.13,BLUE,size=11)
    points(a,x0[~proxy],(y-.13)[~proxy],NULL,size=10,marker='s')
    a.scatter(x0[proxy],(y-.13)[proxy],marker='s',s=12,facecolors='none',edgecolors=NULL,lw=.65,zorder=4)
    a.set(ylim=(len(order)-.5,-.62), yticks=y,yticklabels=order,xlim=(0,106),
          xticks=[0,25,50,75,100],xlabel='Mean arm recovery (%)')
    clean(a)
    label(f,11,10,'●  HG002 T2T-Y',fontsize=6.1,color=BLUE)
    label(f,35,10,'■  GRCh38-Y',fontsize=6.1,color=NULL)
    label(f,11,76,'Open squares denote IR1–IR4 locus proxies.',fontsize=5.7,color=NULL)
    b=ax(f,7,81,w-11,h-83)
    b.axis('off')
    b.set(xlim=(0,10),ylim=(0,4))
    b.text(0,3.8,'P1 homology orientation',weight='bold',fontsize=7.2,va='top')
    for y,name,s in [(2.60,'GRCh38-Y',-1),(1.78,'HG002 T2T-Y',1)]:
        b.text(0,y,name,va='center',fontsize=6.4)
        arrow(b,3.95,5.45,y,BLUE,.27,.18)
        arrow(b,7.85 if s<0 else 6.28,6.28 if s<0 else 7.85,y,
              ORANGE if s<0 else BLUE,.27,.18)
    b.text(0,.91,f'{int(p1.loc["IR","sample_count"])} inverted · {int(p1.loc["DR","sample_count"])} direct',
           fontsize=6.5,va='center')
    b.text(0,.03,'28 conclusive calls among 115 screened',fontsize=5.8,color=NULL,va='bottom')
    return f

def coverage(w,h):
    p='2a'
    a0=data(p,'ir_coverage','hg38_t2t_by_chrom.tsv').pivot(index='chrom',columns='assembly',values='ir_arm_union_pct_chr').loc[CHR]
    s=data(p,'ir_coverage','hg38_t2t_total.tsv').set_index('assembly').total_ir_arm_union_pct
    f=fig(w,h)
    title(f,12,3,'IR-arm coverage by human chromosome')
    label(f,w-36,3,f'● T2T-CHM13v2 {s["T2T-CHM13v2"]:.2f}%',ha='right',fontsize=7.3,weight='bold',color=BLUE)
    label(f,w-5,3,f'■ hg38 {s["hg38"]:.2f}%',ha='right',fontsize=7.3,weight='bold',color=NULL)
    label(f,w-5,7.9,'Genome-wide totals',ha='right',fontsize=5.9,color=NULL)
    a=ax(f,12,13,w-17,h-22)
    i=np.arange(len(a0))
    a.vlines(i,a0.hg38,a0['T2T-CHM13v2'],color=LIGHT,lw=1.05)
    points(a,i,a0.hg38,NULL,10,marker='s')
    points(a,i,a0['T2T-CHM13v2'],BLUE,13)
    a.annotate(f'{a0.iloc[-1]["T2T-CHM13v2"]:.1f}%',(i[-1],a0.iloc[-1]['T2T-CHM13v2']),
               xytext=(-5,2),textcoords='offset points',ha='right',fontsize=6.8,color=BLUE)
    chrom_ticks(a)
    a.set(ylim=(0,85),yticks=[0,25,50,75],ylabel='IR-arm coverage (%)')
    a.grid(axis='y',color=PALE,lw=.65)
    clean(a,left=True)
    return f

def landscape(w,h):
    p='2b'
    bins=data(p,'ir_coverage','t2t_binned_arm_coverage.tsv')
    center=data(p,'ir_coverage','t2t_centromeres.tsv').set_index('chrom')
    out=np.full((len(CHR),int((bins.bin_start//1e6).max())+1),np.nan)
    for i,c in enumerate(CHR):
        s=bins[bins.chrom.eq(c)]
        out[i,(s.bin_start//1e6).to_numpy(dtype=int)]=s.ir_arm_fraction*100
    f=fig(w,h)
    title(f,12,2.5,'T2T-CHM13v2 IR coverage in 1-Mb windows')
    a=ax(f,12,10,w-29,h-19)
    cm=LinearSegmentedColormap.from_list('coverage',[PALE,'#77a9b4',BLUE])
    cm.set_bad(WHITE)
    m=a.imshow(out,aspect='auto',cmap=cm,vmin=0,vmax=100,extent=(0,out.shape[1],len(CHR)-.5,-.5),
             interpolation='none')
    for i,c in enumerate(CHR):
        if c in center.index and np.isfinite(center.loc[c,'centromere_position_bp']):
            a.plot(float(center.loc[c,'centromere_position_bp'])/1e6,i,'|',color=ORANGE,
                   mec=ORANGE,mew=.65,ms=3.9)
    a.set(yticks=np.arange(len(CHR)),yticklabels=[c[3:] for c in CHR],xlabel='Position along native chromosome (Mb)')
    a.tick_params(axis='y',labelsize=5.8)
    clean(a)
    cbax=ax(f,w-13,16,2.3,h-31)
    cb=f.colorbar(m,cax=cbax,ticks=[0,50,100])
    cb.set_label('Coverage (%)',labelpad=2,fontsize=6.3)
    cb.outline.set_visible(False)
    label(f,w-16,3,'│ Active centromere',fontsize=6.3,color=ORANGE,ha='right')
    return f

def mirrors(w,h):
    p='2c'
    q=data(p,'ir_coverage','mirror_by_chrom.tsv')
    path=EXP.parent/'paper_data/mirror_repeats/data/certified_statistics.json'
    SOURCES[p].add('paper_data/mirror_repeats/data/certified_statistics.json')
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

def genome_geometry(w,h):
    p='2d'
    c=data(p,'ir_catalog','chromosome_summary.tsv').set_index('chrom').loc[CHR]
    f=fig(w,h)
    title(f,10,3,'Median geometry by chromosome')
    a=ax(f,12,13,w-15,16)
    b=ax(f,12,35,w-15,h-45)
    for z,col,scale,unit,color in [(a,'arm_p50',1e3,'Arm (kb)',BLUE),(b,'spacer_p50',1e6,'Spacer (Mb)',TEAL)]:
        points(z,range(len(c)),c[col]/scale,color,9)
        z.set(ylabel=unit)
        chrom_ticks(z,size=5.35)
        clean(z,left=True)
        z.grid(axis='y',color=PALE,lw=.7)
    a.set(ylim=(1,3.05),yticks=[1,2,3])
    b.set(ylim=(0,70),yticks=[0,30,60])
    a.tick_params(labelbottom=False,bottom=False)
    return f

def context(w,h):
    p='2e'
    c=data(p,'ir_context','consolidated_enrichment.tsv')
    c=c.assign(text=c.annotation.map({'exon':'Exons','gene_body':'Gene bodies','intron':'Introns',
                                    'intergenic':'Intergenic','repeat_any':'RepeatMasker'}))
    f=fig(w,h)
    title(f,10,3,'Genomic context')
    a=ax(f,19,14,w-26,h-26)
    i=np.arange(len(c))
    estimate(a,2**c.log2_enrichment,i,2**c.null_p025_log2_enrichment,2**c.null_p975_log2_enrichment)
    guide(a,1)
    folds(a,[.5,1,2])
    a.set(xlim=(.43,2),ylim=(-.6,4.65),yticks=i,yticklabels=c.text,xlabel='Enrichment')
    clean(a)
    return f

CATEGORIES = ['Any arm', 'Both · no same-IR match', 'Same IR · opposite arms']
CATEGORY_COLORS = [NULL, TEAL, BLUE]

def small_mutations(w,h):
    p='3a'
    c=data(p,'tcga_snv','by_tissue.tsv').sort_values('fold_enrichment')
    c=c[c.annotation.eq('IR_arm')]
    assert len(c)==25
    f=fig(w,h)
    title(f,7,3,'Small mutations')
    label(f,7,8,'25 tissue groups',color=NULL,fontsize=6.4)
    a=ax(f,17,18,w-20,h-29)
    idx=np.arange(len(c))
    estimate(a,c.fold_enrichment,idx,c.ci95_low,c.ci95_high)
    guide(a,1)
    folds(a,[1,1.5,2,3])
    a.set(ylim=(-.6,len(c)-.4),xlim=(min(.87,c.ci95_low.min()*.95),3.1),yticks=idx,
          yticklabels=c.label, xlabel='Fold enrichment')
    a.tick_params(axis='y',labelsize=5.75)
    a.xaxis.label.set_fontsize(6.4)
    clean(a)
    return f

def breakpoint_diagram(a):
    a.set(xlim=(0,3),ylim=(0,1))
    a.axis('off')
    for i, c in enumerate(CATEGORY_COLORS):
        a.plot([i+.07,i+.93],[.55,.55],color=LIGHT,lw=.65)
        arrow(a,i+.10,i+.31,.55,BLUE,.11,.055)
        arrow(a,i+.77,i+.56,.55,ORANGE,.11,.055)
        if i==1:
            arrow(a,i+.45,i+.39,.55,TEAL,.075,.035)
            arrow(a,i+.81,i+.95,.55,TEAL,.075,.035)
        cuts=[(i+.2,i+.86),(i+.23,i+.88),(i+.22,i+.65)][i]
        a.plot(cuts,[.82,.82],color=INK,lw=.65)
        a.vlines(cuts,.43,.83,color=INK,lw=.75)
        a.text(i+.5,.26,CATEGORIES[i],ha='center',va='top',fontsize=6,color=INK)

def cna_categories(w,h):
    p='3b'
    c=data(p,'tcga_cna','breakpoint_categories.tsv')
    f=fig(w,h)
    title(f,8,3,'CNA boundary configurations')
    b=ax(f,6,9,w-12,15)
    breakpoint_diagram(b)
    a=ax(f,16,25,w-22,h-34)
    idx=np.arange(3)
    a.bar(idx,c.observed_to_expected_ratio,width=.44,color=CATEGORY_COLORS,alpha=.94)
    a.vlines(idx,c.ratio_ci95_low,c.ratio_ci95_high,color=INK,lw=.75,zorder=3)
    for i,x in enumerate(c.observed_to_expected_ratio):
        a.text(i,x+.32,f'{x:.2f}×',ha='center',color=CATEGORY_COLORS[i],weight='bold',fontsize=7)
    guide(a,1,axis='y')
    a.set(xlim=(-.5,2.5),ylim=(0,7.4),xticks=[],yticks=[0,2,4,6],ylabel='Observed / shifted')
    a.spines['bottom'].set_visible(False)
    clean(a,left=True)
    return f

def cna_length(w,h):
    p='3c'
    c=read(p,EXP/'fig3_source_data_20261106/share/fig3C_CNA_length_combined_gain_loss_wide.csv')
    f=fig(w,h)
    title(f,8,3,'Enrichment by CNA segment length')
    a=ax(f,11,17,w-15,h-28)
    keys=['any_arm_breakpoint','exactly_one_breakpoint_in_arm','both_breakpoints_in_arms',
          'same_ir_paired_arm_breakpoint']
    names=['Any arm','Exactly one','Both arms','Same IR']
    cols=[NULL,PURPLE,TEAL,BLUE]
    for i,(k,name,color) in enumerate(zip(keys,names,cols)):
        x=np.arange(len(c))+(i-1.5)*.17
        a.vlines(x,c[f'{k}__ratio_ci95_low'],c[f'{k}__ratio_ci95_high'],color=color,lw=.65,alpha=.7)
        a.scatter(x,c[f'{k}__observed_to_expected_ratio'],color=color,s=9,marker=['s','x','^','o'][i],
                  label=name,linewidths=.6,zorder=4)
    guide(a,1,'y')
    a.set(ylim=(.28,42),xticks=np.arange(len(c)),xticklabels=['<0.1','0.1–1','1–10','10–50','>50'],
          xlabel='CNA segment length (Mb)')
    folds(a,[.5,1,4,16],axis='y')
    clean(a,left=True)
    a.legend(loc='upper center',bbox_to_anchor=(.49,1.48),ncol=2,fontsize=5.7,
             columnspacing=.65,handletextpad=.12,handlelength=1.1)
    return f

def paired_frequency(w,h,p,analysis,heading,minimum):
    c=data(p,analysis,'breakpoint_categories.tsv')
    f=fig(w,h)
    title(f,8,3,heading)
    a=ax(f,27,17,w-38,h-29)
    y=np.arange(3)[::-1]
    for i,row in enumerate(c.itertuples()):
        yy=y[i]
        a.hlines(yy,row.null_mean*100,row.observed_value*100,color=LIGHT,lw=1.35,zorder=1)
        a.hlines(yy,row.null_p2_5*100,row.null_p97_5*100,color=NULL,lw=1.05,zorder=2)
        points(a,row.null_mean*100,yy,NULL,12,marker='s')
        points(a,row.observed_value*100,yy,BLUE,17)
        a.text(1.025,yy,f'{row.observed_to_expected_ratio:.{0 if p=="4a" else 1}f}×'
               if row.observed_to_expected_ratio>20 else f'{row.observed_to_expected_ratio:.2f}×',
               transform=a.get_yaxis_transform(),va='center',color=BLUE,fontsize=6.6,weight='bold')
    a.set(xscale='log',xlim=(minimum,120),ylim=(-.48,2.53),yticks=y,
          yticklabels=['Any arm','Both, no\nsame-IR pair','Same IR,\nopposite arms'],
          ylabel=None, xlabel=('Inversions (%)' if p=='4a' else 'SVs (%)'))
    a.set_xticks([.03,.3,3,30] if p=='3d' else [.08,.8,8,80])
    a.xaxis.set_minor_locator(NullLocator())
    a.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
    clean(a)
    label(f,27,10,'■ Shifted null',color=NULL,fontsize=6.3)
    label(f,49 if w>75 else 44,10,'● Observed',color=BLUE,fontsize=6.3)
    if p=='4a':
        r=c.iloc[-1]
        label(f,26,h-3.4,f'{r.observed_value*100:.1f}% observed  ·  {r.null_mean*100:.4f}% under shifts',
              fontsize=6.9,color=BLUE,weight='bold')
    return f

def sv_offset(w,h):
    p='3e'
    t=data(p,'tcga_sv','homology.tsv')
    c=t[(t.scope=='genome')&(t.orientation_stratum=='all')&t.metric.str.startswith('fraction_d_le_')].copy()
    x=np.array([5,10,20])
    assert len(c)==3 and round(c.iloc[0].observed_tumor_weighted_value*100,1)==88.9
    f=fig(w,h)
    title(f,8,3,'Correspondence in paired SVs')
    a=ax(f,13,15,w-21,h-26)
    a.plot(x,c.observed_tumor_weighted_value*100,'o-',color=BLUE,ms=3.1)
    a.plot(x,c.null_mean*100,'s-',color=NULL,ms=2.5)
    a.vlines(x,c.null_p2_5*100,c.null_p97_5*100,color=NULL,lw=.8)
    a.annotate('88.9%',(5,c.iloc[0].observed_tumor_weighted_value*100),(-1,6),
               textcoords='offset points',ha='center',color=BLUE,fontsize=6.3)
    a.annotate('27.0%',(5,c.iloc[0].null_mean*100),(5,-5),
               textcoords='offset points',ha='left',color=NULL,fontsize=6.3)
    a.set(xlim=(2.2,22),ylim=(0,107),ylabel='Paired events (%)',
          xticks=x,xlabel='Maximum offset (% of arm length)')
    clean(a,left=True)
    return f

def sv_quality(w,h):
    p='3f'
    c=read(p,CONTROL/'tcga_sv_quality_sensitivity.tsv')
    primary=data(p,'tcga_sv','orientation_combined.tsv')
    assert round(primary.iloc[0].observed_to_expected_ratio,1)==402.2
    f=fig(w,h)
    title(f,8,3,'Same-IR enrichment by quality')
    a=ax(f,32,17,w-36,h-31)
    levels=['all','same_sign','opposite_sign']
    for i,key in enumerate(levels):
        c0=c[(c.cohort=='original')&(c.orientation_group==key)].iloc[0]
        c1=c[(c.cohort=='high_quality')&(c.orientation_group==key)].iloc[0]
        y=2-i
        a.plot([c0.enrichment,c1.enrichment],[y+.12,y-.12],color=LIGHT,lw=.85)
        for row,j,col,m in [(c0,.12,BLUE,'o'),(c1,-.12,TEAL,'s')]:
            a.hlines(y+j,row.ratio_ci95_low,row.ratio_ci95_high,color=col,lw=.8)
            points(a,row.enrichment,y+j,col,12,marker=m)
            if key!='opposite_sign':
                value=f'{row.enrichment:.0f}×' if j>0 else f'{row.enrichment:.2f}×'
                a.annotate(value,(row.enrichment,y+j),xytext=(0,4 if j>0 else -4),
                           textcoords='offset points',ha='center',va='bottom' if j>0 else 'top',
                           fontsize=5.8,color=col)
    guide(a,1)
    folds(a,[1,10,100])
    a.set(xlim=(.55,650),ylim=(-.44,2.45),yticks=[2,1,0],yticklabels=[
        'All SVs','Same sign (++ / −−)','Opposite signs (+− / −+)'],
        xlabel='Observed / shifted')
    a.tick_params(axis='y',labelsize=5.9)
    clean(a)
    label(f,31,10,'● Full PASS',color=BLUE,fontsize=5.9)
    label(f,w-2,10,'■ Quality filtered',color=TEAL,ha='right',fontsize=5.9)
    return f

def germline_offset(w,h):
    p='4b'
    c=data(p,'hprc_inversions','homology.tsv')
    r=c.query('scope == "genome" and size_bin == "all_ge_50bp" and metric == "median_d"').iloc[0]
    q=data(p,'hprc_inversions','homology_null_audit.tsv').query(
        'size_bin == "all_ge_50bp" and metric == "median_d"').iloc[0]
    assert round(100*r.observed_value,2)==.86 and round(100*r.null_mean,2)==26.98
    assert round(r.empirical_p,4)==.0051 and q.null_iterations_with_defined_statistic==989
    f=fig(w,h)
    title(f,7,3,'Corresponding positions in inversion pairs')
    a=ax(f,8,14,w-15,18)
    a.set(xlim=(0,10),ylim=(0,2.7))
    a.axis('off')
    a.plot([.36,9.64],[1.3,1.3],color=LIGHT,lw=.75)
    arrow(a,.45,3.65,1.30,BLUE,.30,.3)
    arrow(a,9.55,6.35,1.30,ORANGE,.30,.3)
    for x,base,t in [(1.55,.45,r'$u_L$'),(8.36,9.55,r'$u_R$')]:
        a.vlines(x,1.02,1.77,color=INK,lw=.76)
        a.annotate('',xy=(x,.84),xytext=(base,.84),arrowprops={'arrowstyle':'->','lw':.55,'color':INK})
        a.text((x+base)/2,.65,t,ha='center',fontsize=7,va='top')
    a.plot([1.55,8.36],[1.79,1.79],color=NULL,lw=.62,ls=(0,(3,2)))
    a.text(5,2.04,'Linked inversion breakpoints',ha='center',fontsize=6.5)
    a.text(5,.58,r'Offset = $|u_L - u_R|$',ha='center',fontsize=7.2)
    b=ax(f,17,39,w-24,h-51)
    vals=[100*r.observed_value,100*r.null_mean]
    b.barh([1,0],vals,color=[BLUE,NULL],height=.39)
    b.hlines(0,100*q['null_mean_MC_CI_2.5'],100*q['null_mean_MC_CI_97.5'],color=INK,lw=.9,zorder=7)
    for y,v in zip([1,0],vals):
        b.text(v+(.8 if y==1 else 2.3),y,f'{v:.2f}%',va='center',weight='bold',fontsize=8,color=BLUE if y==1 else INK)
    b.set(xlim=(0,38),ylim=(-.52,1.56),yticks=[1,0],yticklabels=['Observed','Shifted null'],
          xticks=[0,10,20,30],xlabel='Mean of individual median offsets (% of arm length)')
    b.xaxis.label.set_fontsize(6.4)
    clean(b)
    label(f,w-3,35,f'Empirical P = {r.empirical_p:.4f}',ha='right',fontsize=6.8,color=INK)
    return f

def ir_geometry(w,h):
    p='4c'
    c=data(p,'paired_ir_geometry','paired_ir_geometry.tsv')
    s=data(p,'paired_ir_geometry','geometry_summary.tsv')
    assert len(c)==6168 and c.spacer_length_bp.min()>=0
    arm_max=5e5
    spacer_max=2.5e8
    assert c.mean_arm_length_bp.between(1000,arm_max).all()
    assert c.spacer_length_bp.between(0,spacer_max).all()
    f=fig(w,h)
    title(f,8,3,'Geometry of distinct associated IRs')
    names=['HPRC inversions','TCGA same-sign junctions']
    for i,row in enumerate(s.itertuples()):
        d=c[c.cohort.eq(row.cohort)]
        x=13+i*(w-13)/2
        col=[BLUE,ORANGE][i]
        plot_w=(w-32)/2
        a=ax(f,x,26,plot_w-5,h-42)
        top=ax(f,x,16,plot_w-5,8,sharex=a)
        right=ax(f,x+plot_w-4,26,4,h-42,sharey=a)
        a.set_xscale('log')
        a.set_yscale('symlog',linthresh=10,linscale=.8)
        a.scatter(d.mean_arm_length_bp,d.spacer_length_bp,s=2.4 if i else 5,
                  color=col,alpha=.18 if i else .44,lw=0,rasterized=True)
        for v,dim in [(row.median_mean_arm_length_bp,'x'),(row.median_spacer_length_bp,'y')]:
            guide(a,v,dim)
        top.hist(d.mean_arm_length_bp,bins=np.geomspace(1000,arm_max,17),color=col,alpha=.78)
        right.hist(d.spacer_length_bp,bins=np.r_[0,np.geomspace(10,spacer_max,20)],orientation='horizontal',color=col,alpha=.78)
        top.axis('off')
        right.axis('off')
        a.set(xlim=(850,arm_max),ylim=(-2,spacer_max),xticks=[1e3,1e4,1e5,5e5],
              xticklabels=['1','10','100','500'],yticks=[0,1e2,1e4,1e6,1e8],
              yticklabels=['0','0.1','10','1,000','100,000'])
        a.xaxis.set_minor_locator(NullLocator())
        a.yaxis.set_minor_locator(NullLocator())
        a.tick_params(labelsize=5.4,labelleft=not i)
        if i==0:
            a.set_ylabel('Spacer length (kb)',fontsize=6)
        label(f,x,10,f'{names[i]} · {len(d):,} IRs',color=col,fontsize=6.05,weight='bold')
        clean(a,left=not i)
    label(f,w/2,h-4.5,'Mean arm length (kb)',ha='center',fontsize=6.5)
    return f

def snv_geometry(w,h):
    p='4d'
    c=data(p,'hprc_snv','by_chrom.tsv')
    q=data(p,'hprc_snv','genomewide.tsv').iloc[0]
    s=data(p,'hprc_snv','substitution_classes.tsv')
    f=fig(w,h)
    title(f,7,3,'Germline SNV density')
    label(f,w-3,3,'230 individuals',ha='right',fontsize=6.2,color=NULL)
    a=ax(f,11,15,w-14,20)
    xx=np.arange(len(c))
    a.fill_between(xx,c['null_ci_2.5'],c['null_ci_97.5'],color=LIGHT,alpha=.75)
    points(a,xx,c.enrichment_individual_mean,BLUE,8)
    a.set(xticks=[0,5,10,15,21],xticklabels=[1,6,11,16,22],ylim=(.6,2.06),
          yticks=[.75,1,1.5,2],ylabel='Density ratio',xlabel='Autosome')
    a.xaxis.label.set_fontsize(6)
    a.yaxis.label.set_fontsize(6)
    clean(a,left=True)
    label(f,8,45,f'Genome-wide  {q.enrichment_individual_mean:.2f}×',weight='bold',color=BLUE,fontsize=7)
    b=ax(f,14,52,w-19,h-63)
    guide(b,1)
    b.hlines(range(len(s)),1,s.enrichment_individual_mean,color=LIGHT,lw=.8)
    points(b,s.enrichment_individual_mean,range(len(s)),BLUE,9)
    b.set(yticks=range(len(s)),yticklabels=[x.replace('>','→') for x in s.substitution_class],
          xlim=(.95,2.15),xticks=[1,1.5,2],xlabel='IR / non-IR density')
    b.tick_params(axis='y',labelsize=5.8)
    clean(b)
    return f

def ape_summary(w,h):
    p='5a'
    c=data(p,'primate_comparison','genome_summary.tsv').set_index('species').loc[SPECIES]
    f=fig(w,h)
    title(f,29,3,'Inverted homology in seven ape assemblies')
    for i,col in enumerate(['arm_coverage_percent','median_arm_bp','N_IRs']):
        x=[30,83,131][i]
        a=ax(f,x,18,[43,38,42][i],h-28)
        vals=c[col]/[1,1e3,1e6][i]
        colors=[BLUE]+[TEAL]*6
        y=np.arange(7)[::-1]
        bounds=[(0,29),(0,4.1),(0,60)][i]
        a.hlines(y,0,vals,color=LIGHT,lw=1.05)
        for yy,v,color in zip(y,vals,colors):
            points(a,v,yy,color,13 if color==BLUE else 10)
            a.text(v+(bounds[1]*.035),yy,f'{v:.1f}' if i!=1 else f'{v:.2f}',va='center',
                   fontsize=6.4,weight='bold' if color==BLUE else 'normal',color=color)
        a.set(xlim=bounds,ylim=(-.45,6.45),xticks=[[0,10,20],[0,1,2,3],[0,20,40]][i],
              yticks=y,yticklabels=SPECIES_NAMES if i==0 else [])
        clean(a)
        label(f,x,11,['IR-arm coverage (%)','Median arm length (kb)','Retained IR calls (millions)'][i],
              fontsize=6.9,weight='bold')
    return f

def genomic_locus(w,h,p,case):
    q=data(p,'primate_case_study','architecture_plot_rows.tsv')
    q=q[q.candidate_id.eq(case)].set_index('species').loc[SPECIES]
    parsed=[json.loads(s) for s in q.blocks_relative_bp_json]
    max_arm=max(e-s for blocks in parsed for s,e,_ in blocks)
    f=fig(w,h)
    labels={'C004':'Paired inverted blocks in African apes','C034':'Spacer variation in inverted pairs',
            'C022':'Direct blocks in gorilla'}
    title(f,7,3,case)
    label(f,7,8.7,labels[case],fontsize=6.05,color=NULL)
    a=ax(f,1.5,16,w-2.5,h-26)
    a.set(xlim=(0,10),ylim=(-.9,6.76))
    a.axis('off')
    for i,(blocks,name) in enumerate(zip(parsed,SHORT_SPECIES)):
        y=6-i
        a.text(.04,y,name,va='center',fontsize=5.9)
        if not blocks:
            a.text(3.16,y,'Unresolved',va='center',color=NULL,fontsize=6)
            continue
        cursor=3.18
        for j,(start,end,strand) in enumerate(blocks):
            if j:
                gap=start-blocks[j-1][1]
                width=.67+.33*(np.log10(max(1,gap))/7)
                a.plot([cursor,cursor+width],[y,y],color=NULL,lw=.7)
                if gap>=100000:
                    xx=cursor+width/2
                    a.plot([xx-.07,xx+.04],[y-.11,y+.11],color=WHITE,lw=1.7,zorder=3)
                    a.plot([xx-.07,xx+.04],[y-.11,y+.11],color=NULL,lw=.5,zorder=4)
                gap_label=f'{gap/1e6:.2f} Mb' if gap>=1e6 else (f'{gap/1e3:.1f} kb' if gap>=1000 else f'{gap} bp')
                a.text(cursor+width/2,y+.19,gap_label,ha='center',fontsize=5.15,color=INK)
                cursor+=width
            width=1.42*(end-start)/max_arm
            x1,x2=(cursor,cursor+width) if strand=='+' else (cursor+width,cursor)
            arrow(a,x1,x2,y,BLUE if strand=='+' else ORANGE,width=.18,head=.19)
            a.text(cursor+width/2,y-.20,f'{(end-start)/1000:.1f}',va='top',ha='center',
                   fontsize=5.15,color=NULL)
            cursor+=width
        if len(blocks)==1:
            a.text(cursor+.14,y,'One block',va='center',fontsize=5.5,color=NULL)
    label(f,7,h-4.5,'Block lengths in kb · gaps compressed',fontsize=5.6,color=NULL)
    return f

def algorithm_flow(w,h):
    SOURCES['1a_flow'].update(SOURCES['1a'])
    f=fig(w,h)
    title(f,5,3,'From seed clusters to retained IRs')
    a=ax(f,5,12,w-10,h-17)
    a.set(xlim=(0,10),ylim=(0,6.6))
    a.axis('off')
    steps=[('Cluster exact reverse-complement seeds','Group seeds by their inferred center'),
           ('Check seed support and known repeats','Skip candidates that overlap accepted anchors'),
           ('Extend the surviving candidate','Banded alignment inward, then outward'),
           ('Retain the repeat and update the cache','Consolidate repeated calls across sweeps')]
    for i,(name,sub) in enumerate(steps):
        y=5.72-i*1.62
        a.add_patch(Rectangle((.1,y-.62),9.5,1.23,facecolor=PALE,lw=0))
        a.plot([.1,.1],[y-.62,y+.61],lw=1.0,color=BLUE,solid_capstyle='butt')
        a.text(.38,y+.14,name,weight='bold',fontsize=7.05,va='center')
        a.text(.38,y-.26,sub,fontsize=6.35,color=NULL,va='center')
        if i<len(steps)-1:
            a.annotate('',xy=(4.85,y-1.00),xytext=(4.85,y-.64),
                       arrowprops={'arrowstyle':'->','lw':.65,'color':NULL})
    return f
