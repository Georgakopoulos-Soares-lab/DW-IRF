#!/usr/bin/env python3
"""Plot five primate IR cases using only packaged data and paper styling."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, PURPLE, GRAY, plt

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT/'data', ROOT/'plots'
SPECIES = ['human','chimpanzee','bonobo','gorilla','sumatran_orangutan','bornean_orangutan','siamang']
LABELS = ['Human','Chimpanzee','Bonobo','Gorilla','Sumatran orangutan','Bornean orangutan','Siamang']
TITLES = {
    'C022':'TRIM43/GPAT2: copy orientation across primates',
    'C034':'SNX6: IR spacer remodeling across primates',
    'C187':'ARHGEF35/ARHGEF5: candidate human inverted-duplication gain',
    'C173':'Chromosome 13: candidate bonobo arm loss or rearrangement',
    'C004':'Chromosome 5 LINE/L1: African-ape IR architecture',
}


def read(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def tree_panel(ax, rows):
    leaf = {s:(4,i) for i,s in enumerate(SPECIES)}
    def join(x,children):
        ys = [y for _,y in children]
        ax.plot([x,x],[min(ys),max(ys)],color=GRAY,lw=1.2)
        for cx,cy in children:
            ax.plot([x,cx],[cy,cy],color=GRAY,lw=1.2)
        return x,sum(ys)/len(ys)
    pan = join(3.5,[leaf['chimpanzee'],leaf['bonobo']])
    hp = join(3.0,[leaf['human'],pan])
    african = join(2.5,[hp,leaf['gorilla']])
    pongo = join(2.3,[leaf['sumatran_orangutan'],leaf['bornean_orangutan']])
    apes = join(1.6,[african,pongo])
    join(.6,[apes,leaf['siamang']])
    for i,(label,r) in enumerate(zip(LABELS,rows)):
        suffix = ' [M]' if r['orthology_status'].startswith('moderate') else ''
        ax.text(4.15,i,label+suffix,va='center',fontsize=9)
        ax.text(4.15,i+.25,r['chrom'] or 'Chromosome unresolved',va='center',fontsize=7.5,color=GRAY)
    ax.set(xlim=(.2,10),ylim=(6.7,-.7))
    ax.axis('off')
    ax.set_title('A  Species relationships',loc='left',fontweight='bold',fontsize=12)
    ax.text(.6,6.6,'Cladogram; M = moderate flank orthology',fontsize=8,color=GRAY)


def structure_panel(ax,rows):
    drawings = []
    for r in rows:
        blocks = json.loads(r['blocks_relative_bp_json'])
        cursor,previous,draw = 0,None,[]
        for start,end,strand in blocks:
            gap = (start-previous)/1000 if previous is not None else 0
            shown_gap = min(gap,100)
            draw.append((cursor,shown_gap,gap,(end-start)/1000,strand))
            cursor += shown_gap+(end-start)/1000
            previous = end
        drawings.append((draw,cursor))
    width = max(cursor for _,cursor in drawings)
    identity_x = width*1.13
    for i,(r,(draw,cursor)) in enumerate(zip(rows,drawings)):
        if i==0: ax.axhspan(-.45,.45,color='#EEF2F7',zorder=-1)
        if not draw:
            ax.text(0,i,r['display_note'],va='center',fontsize=9,color=GRAY)
            continue
        single = len(draw)==1
        for cursor,shown_gap,gap,length,strand in draw:
            if shown_gap:
                ax.plot([cursor,cursor+shown_gap],[i,i],color=GRAY,lw=1.1)
                label = f'{gap:.3f}' if gap<1 else f'{gap:.1f}'
                ax.text(cursor+shown_gap/2,i-.23,label,ha='center',fontsize=8,color=GRAY)
                if gap>100:
                    ax.text(cursor+shown_gap/2,i,'//',ha='center',va='center',fontsize=10,
                            bbox=dict(facecolor='white',edgecolor='none',pad=.2))
            cursor += shown_gap
            color = GRAY if single else BLUE if strand=='+' else PURPLE
            head = min(length*.25,max(width*.012,.3))
            ax.arrow(cursor if strand=='+' else cursor+length,i,
                     length if strand=='+' else -length,0,width=.13,head_width=.25,
                     head_length=head,length_includes_head=True,color=color)
            ax.text(cursor+length/2,i+.3,f'{length:.1f}',ha='center',fontsize=8)
        if single:
            ax.text(cursor+length+width*.025,i,r['display_note'].replace('; ','\n'),
                    va='center',fontsize=8,color=GRAY)
        value = r['identity_pct']
        value = f'{float(value):.2f}' if '–' not in value else value
        ax.text(identity_x,i,f"{value}% {r['identity_metric']}",va='center',fontsize=8)
    ax.text(identity_x,-.55,'Identity / metric',fontsize=9)
    ax.set(xlim=(-width*.025,width*1.58),ylim=(6.7,-.7))
    ax.set_yticks([])
    ax.set_xticks([])
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.set_title('B  Observed architecture',loc='left',fontweight='bold',fontsize=12)
    ax.text(0,6.6,'Lengths/gaps in kb; gaps >100 kb compressed (//)',fontsize=8,color=GRAY)


def main():
    human = read('top_candidates.tsv')
    rows = read('architecture_plot_rows.tsv')
    OUT.mkdir(exist_ok=True)
    for h in human:
        cid = h['candidate_id']
        byspecies = {r['species']:r for r in rows if r['candidate_id']==cid}
        assert set(byspecies)==set(SPECIES)
        ordered = [byspecies[s] for s in SPECIES]
        fig = plt.figure(figsize=(12,5.7),layout='constrained')
        gs = fig.add_gridspec(1,2,width_ratios=[3.0,6.5])
        tree_panel(fig.add_subplot(gs[0]),ordered)
        structure_panel(fig.add_subplot(gs[1]),ordered)
        fig.suptitle(f'{cid} — {TITLES[cid]}',fontsize=15,fontweight='bold')
        if cid=='C022':
            note = 'Human = catalogue IR; nonhuman = validated homologous blocks. Siamang paired architecture unresolved; gorilla orthology moderate.'
        elif cid=='C034':
            note = 'Catalogue IR arms in all seven assemblies. Ancestral spacer changes are not reconstructed.'
        else:
            note = 'IRF = catalogue arm identity; H:block = human-to-single-block alignment identity. A single detected block or unresolved row does not prove absence.'
        fig.supxlabel(note+'\nOne primary assembly per species.',fontsize=8)
        stem = f'{cid}_case_study'
        fig.savefig(OUT/f'{stem}.pdf')
        fig.savefig(OUT/f'{stem}.png',dpi=300)
        plt.close(fig)
        print('Saved',stem,'PDF / 300-DPI PNG')


if __name__=='__main__':
    main()
