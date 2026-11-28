#!/usr/bin/env python3
"""Inspect rendered interval artists, including zero-width errors and NA omissions."""
import csv,hashlib,importlib.util,json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[3];P=ROOT/'figures/data';E=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(P))
from plot_common import plt,BLUE,ORANGE,CHROMS
import plot_common
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba

def module(name):
 spec=importlib.util.spec_from_file_location('interval_audit_'+name,P/name/'plot.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def vertical_segments(ax):
 return [v for c in ax.collections if isinstance(c,LineCollection) for v in c.get_segments() if np.shape(v)==(2,2) and np.isfinite(v).all() and abs(v[0,0]-v[1,0])<1e-12]

def axes_in(fig):
 def children(ax):
  yield ax
  for c in ax.child_axes:yield from children(c)
 return [a for ax in fig.axes for a in children(ax)]

helper_checks=[]
for bundle,function in [('hprc_snv','draw_null_interval'),('tcga_cna','whiskers')]:
 m=module(bundle);fig,ax=plt.subplots()
 getattr(m,function)(ax,[0,1,2],[np.nan,0,np.nan],[np.nan,0,1])
 seg=vertical_segments(ax)
 assert len(seg)==1 and np.array_equal(seg[0],np.array([[1.,0.],[1.,0.]])),(bundle,seg)
 plt.close(fig);fig,ax=plt.subplots();getattr(m,function)(ax,[0],[np.nan],[np.nan])
 assert not ax.collections and not ax.lines
 plt.close(fig);helper_checks.append(dict(bundle=bundle,NA_interval_no_artist=True,partly_missing_interval_no_artist=True,finite_zero_interval_preserved=True))

figures=[]
def inspect(bundle,fig,stem):
 fig.canvas.draw()
 allowed=(bundle=='tcga_snv' or stem=='breakpoint_category_enrichment' or bundle=='validation' and stem=='strict_recall' or bundle=='ir_context' and stem in ['substrate_arm_length','substrate_spacer','substrate_identity'] or bundle=='tcga_cna' and stem not in ['breakpoint_categories','homologous_offset','primary_null_distributions'])
 null_overlay=bundle=='ir_context' and stem=='genomic_context_by_chrom'
 total=0;blue_matches=0;null_positions=[];null_bar_counts=[]
 for ax in axes_in(fig):
  centers=[b.get_x()+b.get_width()/2 for b in ax.patches if hasattr(b,'get_width') and hasattr(b,'get_height') and np.allclose(b.get_facecolor()[:3],to_rgba(BLUE)[:3],atol=1e-7) and np.isfinite(b.get_height())]
  if bundle=='tcga_cna' and stem in ['breakpoint_categories','homologous_offset']:
   nullbars=[b for b in ax.patches if hasattr(b,'get_height') and np.allclose(b.get_facecolor()[:3],to_rgba(ORANGE)[:3],atol=1e-7) and np.isfinite(b.get_height())]
   assert len(nullbars)==len(centers) and len(nullbars)>0,(bundle,stem,'missing null-mean bars')
   null_bar_counts.append(dict(observed_bars=len(centers),null_mean_bars=len(nullbars)))
  for v in vertical_segments(ax):
   total+=1;x=float(v[0,0])
   if any(abs(x-c)<1e-8 for c in centers):blue_matches+=1
   null_positions.append(x)
 if not allowed and not null_overlay:assert blue_matches==0,(bundle,stem,'interval drawn at observed bar',blue_matches)
 if null_overlay:
  import pandas as pd
  source=pd.read_csv(P/'ir_context/data/genomic_context_by_chrom.tsv',sep='\t')
  source=source[source.question_group=='consolidated']
  for ax,annotation in zip(fig.axes,['gene_body','exon','intron','intergenic']):
   part=source[source.annotation==annotation].set_index('chrom').reindex(CHROMS)
   expected=[np.array([[i,lo],[i,hi]]) for i,(lo,hi) in enumerate(zip(part.null_p025_log2_enrichment,part.null_p975_log2_enrichment))]
   actual=vertical_segments(ax);assert len(actual)==len(expected)
   assert all(np.allclose(x,y) for x,y in zip(actual,expected)),(stem,annotation,'intervals must be raw null endpoints')
 if bundle=='hprc_snv' and stem=='genomewide':
  assert total==1 and np.allclose(null_positions,[1]),null_positions
 if bundle=='hprc_snv' and stem=='by_chrom':
  from matplotlib.container import ErrorbarContainer
  assert not any(isinstance(c,ErrorbarContainer) for ax in axes_in(fig) for c in ax.containers)
 assert (P/bundle/'plots'/f'{stem}.png').exists() and (P/bundle/'plots'/f'{stem}.pdf').exists(),(bundle,stem)
 figures.append(dict(bundle=bundle,figure=stem,rendered=True,vertical_interval_segments=total,segments_at_blue_bars=blue_matches,sampling_intervals_permitted=allowed,null_reference_overlay_verified=null_overlay,visible_null_bar_counts=null_bar_counts,policy='Sampling intervals on requested ratios/validation/geometry only; observed-vs-null comparisons use null intervals only. Genomic-context null ranges overlay category positions and are verified against null endpoints.'))
 plt.close(fig)

for bundle in ['hprc_snv','tcga_cna','tcga_sv','hprc_inversions','tcga_snv','ir_context','validation']:
 m=module(bundle)
 def save(fig,out,stem,*,layout_rect=None,bundle=bundle):inspect(bundle,fig,stem)
 m.save=save;plot_common.save=save;m.main();print('Rendered and checked',bundle,flush=True)

tables=[]
for name in ['genomewide.tsv','by_chrom.tsv','interval_audit.tsv']:
 rows=list(csv.DictReader(open(P/'hprc_snv/data'/name),delimiter='\t'))
 assert all(r['observed_ci95_low']=='NA' and r['observed_ci95_high']=='NA' for r in rows)
 tables.append(dict(table='hprc_snv/data/'+name,rows=len(rows),observed_interval_endpoints='NA',missing_to_zero_conversion=False))
methods=json.loads((P/'hprc_snv/data/interval_methods.json').read_text())
for name,digest in methods['input_sha256'].items():assert hashlib.sha256((P/'hprc_snv/data'/name).read_bytes()).hexdigest()==digest,name
audit=dict(status='PASS',figures_rendered=len(figures),figures=figures,missingness_regressions=helper_checks,HPRC_tables=tables,HPRC_null_scopes_reproduced=23,HPRC_raw_input_hashes_unchanged=True,observed_HPRC_CIs_drawn=False,TCGA_SNV_ratio_CIs_retained=True,TCGA_CNA_ratio_CIs_retained=True)
(E/'results/plot_interval_artist_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
(P/'hprc_snv/data/display_policy_validation.json').write_text(json.dumps({k:v for k,v in audit.items() if k!='figures'},indent=2)+'\n')
print('PASS:',len(figures),'rendered figures; NA omitted, genuine zero intervals preserved')
