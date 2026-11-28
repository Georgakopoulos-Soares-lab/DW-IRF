#!/usr/bin/env python3
"""Integrate audited TCGA patient CIs and recomputed circular-only CNA tables."""
import argparse,csv,json,math,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
EXP=Path(__file__).resolve().parents[1]
R=EXP/'results';P=ROOT/'figures/data'
parser=argparse.ArgumentParser();parser.add_argument('--snv-only',action='store_true')
parser.add_argument('--cna-only',action='store_true')
parser.add_argument('--use-existing-null-summaries',action='store_true',help='Attach observed CIs for figure review while independent null recollection is running.')
args=parser.parse_args()
def read(path):
 with path.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(path,rows):
 fields=list(dict.fromkeys(k for r in rows for k in r))
 if 'null_interval_method' in fields:
  fields=[k for k in fields if k!='null_interval_method']+['null_interval_method']
 with path.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def close(x,y):
 x,y=float(x),float(y)
 return (math.isnan(x) and math.isnan(y)) or math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-12)
audit=[];secondary_corrections=[];ratio_rows=[]
for bundle in ['tcga_snv','tcga_cna']:
 backup=EXP/'inputs'/f'baseline_{bundle}'
 if not backup.exists():shutil.copytree(P/bundle/'data',backup)
if not args.cna_only:
 snv={(r['scope'],r['label']):r for r in read(R/'tcga_snv_bootstrap_ci.tsv')}
 for file,scope,labelkey in [('genomewide.tsv','genomewide',None),('by_cancer.tsv','cancer','cancer'),('by_tissue.tsv','tissue','tissue')]:
  path=P/'tcga_snv/data'/file;rows=read(EXP/'inputs/baseline_tcga_snv'/file)
  for row in rows:
   key=(scope,row[labelkey] if labelkey else 'all');ci=snv[key]
   assert int(row['mutation_events_total'])==int(ci['mutation_events_total'])
   assert int(row['mutation_events_in_annotation'])==int(ci['mutation_events_in_annotation'])
   assert close(row['fold_enrichment'],ci['fold_enrichment'])
   for k in ['n_patients','ci95_low','ci95_high','log2_ci95_low','log2_ci95_high','bootstrap_replicates','seed','interval_method']:row[k]=ci[k]
  write(path,rows)
  shutil.copy2(R/'tcga_snv_per_patient.tsv',P/'tcga_snv/data/per_patient.tsv')
  shutil.copy2(R/'tcga_snv_bootstrap_ci.tsv',P/'tcga_snv/data/bootstrap_intervals.tsv')
  audit.append(dict(bundle='tcga_snv',table=file,rows=len(rows),original_counts_and_estimates_reproduced=True))

if args.snv_only:
 (R/'snv_paper_table_integration_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
 print('Validated and updated TCGA mutation genome/cancer/tissue confidence intervals.')
 raise SystemExit(0)

cna=read(R/'tcga_cna_bootstrap_ci.tsv')
bootstrap={(r['scope'],r['length_stratum'],r['metric'],r['boundary_type'],r['distance_bin']):r for r in cna}
def key(r):return tuple(r.get(k,'') for k in ['chrom','null_model','cna_type','length_stratum','metric','boundary_type','distance_bin'])
for out,source,metrics in [
 ('breakpoint_genomewide.tsv','cna_null_counts_genomewide.tsv',['any_arm_breakpoint','exactly_one_breakpoint_in_arm','both_breakpoints_in_arms']),
 ('single_genomewide.tsv','cna_null_counts_genomewide.tsv',['single_arm_breakpoint_outside_same_ir']),
 ('paired_genomewide.tsv','cna_null_counts_genomewide.tsv',['same_ir_paired_arm_breakpoint']),
 ('breakpoint_by_chrom.tsv','cna_null_counts_by_chrom.tsv',['any_arm_breakpoint','exactly_one_breakpoint_in_arm','both_breakpoints_in_arms']),
 ('single_by_chrom.tsv','cna_null_counts_by_chrom.tsv',['single_arm_breakpoint_outside_same_ir']),
 ('paired_by_chrom.tsv','cna_null_counts_by_chrom.tsv',['same_ir_paired_arm_breakpoint']),
 ('homology_genomewide.tsv','cna_null_homology_genomewide.tsv',None),
 ('homology_by_chrom.tsv','cna_null_homology_by_chrom.tsv',None),
 ('boundary_distance.tsv','cna_null_boundary_complete_genomewide.tsv',None),
 ('boundary_distance_by_chrom.tsv','cna_null_boundary_complete_by_chrom.tsv',None),
]:
 path=P/'tcga_cna/data'/out
 old={key(r):r for r in read(EXP/'inputs/baseline_tcga_cna'/out) if r['null_model']=='circular_shift_null'}
 rows=list(old.values()) if args.use_existing_null_summaries else [r for r in read(R/source) if metrics is None or r['metric'] in metrics]
 assert {key(r) for r in rows}==set(old),(out,len(rows),len(old))
 for r in rows:
  original=old[key(r)]
  value='observed_value' if 'observed_value' in r else 'observed_fraction'
  assert close(r[value],original[value]),(out,key(r),r[value],original[value])
  assert int(r['null_iterations'])>=999
  if r['cna_type']=='all':assert int(r['null_iterations'])==1000
  for k in ['null_mean','null_p2_5','null_p97_5','p_empirical']:
   if math.isfinite(float(r[k])) and not close(r[k],original[k]):
    assert out.startswith('boundary_distance') and r['cna_type']!='all' and int(r['null_iterations'])==999,(out,key(r),k,r[k],original[k])
    secondary_corrections.append(dict(table=out,key=key(r),field=k,old=original[k],new=r[k],reason='Excluded an incomplete secondary circular-shift iteration'))
  scope=r.get('chrom','genomewide')
  metric=r.get('metric','boundary_distance')
  ci=bootstrap.get((scope,r['length_stratum'],metric,r.get('boundary_type',''),r.get('distance_bin',''))) if r['cna_type']=='all' else None
  r['null_interval_method']=f"2.5th-97.5th percentiles of {r['null_iterations']} complete stored circular shifts"
  if ci:
   assert close(ci['observed_value'],r[value]),(out,key(r),ci['observed_value'],r[value])
   r.update(bootstrap_replicates=ci['bootstrap_replicates'],bootstrap_seed=ci['seed'],ratio_ci_method=ci['interval_method']+'; endpoints divided by fixed circular-null mean')
   if float(r['null_mean'])>0:
    r['ratio_ci95_low']=float(ci['ci95_low'])/float(r['null_mean'])
    r['ratio_ci95_high']=float(ci['ci95_high'])/float(r['null_mean'])
   else:r['ratio_ci95_low']=r['ratio_ci95_high']=''
  else:
   r.update(bootstrap_replicates='',bootstrap_seed='',ratio_ci95_low='',ratio_ci95_high='',ratio_ci_method='Not bootstrapped: unplotted gain/loss or chromosome-length stratum')
  for k in ['observed_ci95_low','observed_ci95_high','observed_ci_method']:r.pop(k,None)
  if r['ratio_ci95_low']!='':
   ratio_rows.append(dict(source_table=out,**{k:r.get(k,'') for k in ['chrom','cna_type','length_stratum','metric','boundary_type','distance_bin','observed_to_expected_ratio','ratio_ci95_low','ratio_ci95_high','bootstrap_replicates','bootstrap_seed','ratio_ci_method']}))
 write(path,rows)
 n_corrected=sum(x['table']==out for x in secondary_corrections)
 audit.append(dict(bundle='tcga_cna',table=out,rows=len(rows),original_observed_reproduced=True,plotted_all_CNA_null_summaries_reproduced=True,secondary_null_fields_corrected=n_corrected,independent_null_recollection_checked=not args.use_existing_null_summaries,pairing_rows=0))
dist=read(P/'tcga_cna/data/homology_distribution.tsv') if args.use_existing_null_summaries else read(R/'cna_null_homology_distribution.tsv')
dist=[r for r in dist if r['model']!='ir_pairing_null']
assert not any(r['model']=='ir_pairing_null' for r in dist)
write(P/'tcga_cna/data/homology_distribution.tsv',dist)
write(P/'tcga_cna/data/ratio_bootstrap_intervals.tsv',ratio_rows)
(P/'tcga_cna/data/bootstrap_intervals.tsv').unlink(missing_ok=True)
if (R/'cna_primary_circular_null_draws.tsv').exists():shutil.copy2(R/'cna_primary_circular_null_draws.tsv',P/'tcga_cna/data/primary_circular_null_draws.tsv')
shutil.copy2(R/'tcga_cna_patient_blocks.npz',P/'tcga_cna/data/patient_blocks.npz')
if not args.use_existing_null_summaries:
 shutil.copy2(R/'cna_boundary_trace_completeness.json',P/'tcga_cna/data/null_trace_completeness.json')
 (P/'tcga_cna/data/secondary_null_trace_corrections.json').write_text(json.dumps(secondary_corrections,indent=2)+'\n')
for b in (['tcga_cna'] if args.cna_only else ['tcga_snv','tcga_cna']):
 methods=json.loads((P/b/'data/interval_methods.json').read_text())
 if b=='tcga_cna':
  methods.pop('observed_interval',None)
  methods.update(observed_display='Fixed measured event fractions/offsets; no observed percentage confidence intervals.',null_display='All 1000 primary circular-shift draws, with central 95% null reference interval; not a CI for the null mean.',ratio_interval='Patient-block bootstrap endpoints divided by the fixed circular-null mean; CIs are attached only to enrichment ratios.',cna_median='Original 0.01-bin median retained for observed point and each null draw.',pairing_null_used=False)
 (P/b/'data/interval_methods.json').write_text(json.dumps(methods,indent=2)+'\n')
(R/'paper_table_integration_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
(R/'secondary_null_trace_corrections.json').write_text(json.dumps(secondary_corrections,indent=2)+'\n')
print('Validated and updated',len(audit),'paper tables; CNA circular null only.')
