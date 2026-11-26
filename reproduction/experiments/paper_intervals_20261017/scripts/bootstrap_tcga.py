#!/usr/bin/env python3
"""Patient-block percentile bootstrap of the unchanged pooled TCGA estimators."""
import argparse,csv,gzip,json
from collections import defaultdict
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--exp',type=Path,required=True);p.add_argument('--replicates',type=int,default=5000);a=p.parse_args()
R=a.exp/'results';B=a.replicates;SEED=20261017
def read(path):
 with (gzip.open(path,'rt') if path.suffix=='.gz' else path.open()) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(name,rows):
 with (R/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
def ci(v):
 v=np.asarray(v);v=v[np.isfinite(v)];return np.quantile(v,[.025,.975],method='linear').tolist() if len(v) else [float('nan')]*2
def draws_sums(x,rng):
 n=len(x)
 for start in range(0,B,64):
  weights=rng.multinomial(n,np.full(n,1/n),size=min(64,B-start)).astype(float)
  yield weights@x

# Mutation events: retain the original coverage-based estimator, with patients
# as independent bootstrap blocks, not the 830 million individual event rows.
patients=defaultdict(lambda:np.zeros(2,dtype=np.int64));files=set()
for i in range(8):
 for r in read(R/f'snv_patients_{i}.tsv'):
  files.add(r['source_file']);patients[r['patient_id'],r['cancer']]+=np.array([int(r['mutation_events_total']),int(r['mutation_events_in_annotation'])])
assert len(files)==8942
seen=defaultdict(set)
for patient,cancer in patients:seen[patient].add(cancer)
assert all(len(v)==1 for v in seen.values()),'A patient occurs in multiple cancer groups'
pr=[dict(patient_id=pat,cancer=can,mutation_events_total=int(v[0]),mutation_events_in_annotation=int(v[1])) for (pat,can),v in sorted(patients.items())]
write('tcga_snv_per_patient.tsv',pr)
expected=333671335/3088269832
assert sum(r['mutation_events_total'] for r in pr)==830199114
assert sum(r['mutation_events_in_annotation'] for r in pr)==132364667
tmap={r['code']:r['tissue'] for r in read(a.exp/'inputs/tcga_tissue_type_mapping.tsv')}
groups=[('genomewide','all',pr)]
for can in sorted({r['cancer'] for r in pr}):groups.append(('cancer',can,[r for r in pr if r['cancer']==can]))
for tissue in sorted(set(tmap.values())):
 rows=[r for r in pr if tmap[r['cancer'].removeprefix('TCGA-')]==tissue]
 if rows:groups.append(('tissue',tissue,rows))
snv=[]
for gi,(scope,label,rows) in enumerate(groups):
 x=np.array([[r['mutation_events_total'],r['mutation_events_in_annotation']] for r in rows],dtype=float)
 rng=np.random.default_rng(SEED+gi)
 boots=np.concatenate([s[:,1]/s[:,0]/expected for s in draws_sums(x,rng)])
 lo,hi=ci(boots);point=x[:,1].sum()/x[:,0].sum()/expected
 snv.append(dict(scope=scope,label=label,n_patients=len(x),mutation_events_total=int(x[:,0].sum()),mutation_events_in_annotation=int(x[:,1].sum()),fold_enrichment=point,ci95_low=lo,ci95_high=hi,log2_ci95_low=np.log2(lo),log2_ci95_high=np.log2(hi),bootstrap_replicates=B,seed=SEED+gi,interval_method='patient-block percentile bootstrap; original event-pooled estimator'))
write('tcga_snv_bootstrap_ci.tsv',snv)
print('SNV intervals complete',snv[0],flush=True)

# CNA summaries preserve all original aliquot records, but bootstrap patients
# (12-character TCGA barcode), carrying every aliquot/event of each patient.
values=defaultdict(dict);n_aliquots=set()
for chrom in [f'chr{i}' for i in range(1,23)]+['chrX','chrY']:
 with gzip.open(R/f'{chrom}.cna_patients.tsv.gz','rt') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   patient=r['patient_id'];n_aliquots.add(r['aliquot_id']);length=r['length_stratum']
   v=np.array([int(r[k]) for k in ['n','any','exactly_one','both','paired','single','hom_n','hom05','hom10','hom20']]+[int(r[f'boundary_{b}_{d}']) for b in range(4) for d in range(5)]+[int(x) for x in r['hist'].split(',')],dtype=np.int64)
   keys=[('genomewide',length)]
   if length=='all_lengths':keys.append((chrom,length))
   for key in keys:
    if patient not in values[key]:values[key][patient]=np.zeros(130,dtype=np.int64)
    values[key][patient]+=v
 print('Loaded CNA patient blocks',chrom,flush=True)
patient_ids=sorted(values['genomewide','all_lengths'])
assert sum(v[0] for v in values['genomewide','all_lengths'].values())==22991924
npz={'patient_ids':np.array(patient_ids)}
METRICS=['any_arm_breakpoint','exactly_one_breakpoint_in_arm','both_breakpoints_in_arms','same_ir_paired_arm_breakpoint','single_arm_breakpoint_outside_same_ir','median_d_homology','fraction_d_le_0.05','fraction_d_le_0.10','fraction_d_le_0.20']
BOUNDARIES=['left_outer','left_inner','right_inner','right_outer'];DIST=['inside_arm','0_1kb','1_10kb','10_50kb','50_100kb']
def statistics(s):
 with np.errstate(divide='ignore',invalid='ignore'):
  event=s[:,1:6]/s[:,[0]]
  hist=s[:,30:];hn=hist.sum(axis=1)
  median=(np.argmax(np.cumsum(hist,axis=1)>=(hn[:,None]+1)/2,axis=1)+.5)/100
  median[hn==0]=np.nan
  hom=s[:,7:10]/s[:,[6]]
  boundary=s[:,10:30]/(2*s[:,[0]])
 return np.column_stack([event,median,hom,boundary])
cna=[];keys=sorted(values)
for ki,key in enumerate(keys):
 scope,length=key
 x=np.array([values[key].get(p,np.zeros(130,dtype=np.int64)) for p in patient_ids],dtype=float)
 npz[f'{scope}__{length}']=x.astype(np.int64)
 point=statistics(x.sum(axis=0)[None,:])[0]
 seed=SEED+1000+ki;rng=np.random.default_rng(seed)
 boot=np.concatenate([statistics(s) for s in draws_sums(x,rng)])
 intervals=np.nanquantile(boot,[.025,.975],axis=0,method='linear')
 for mi,value in enumerate(point):
  n_valid=int(np.isfinite(boot[:,mi]).sum())
  if n_valid<B:intervals[:,mi]=np.nan
  boundary_type=BOUNDARIES[(mi-9)//5] if mi>=9 else ''
  distance_bin=DIST[(mi-9)%5] if mi>=9 else ''
  metric=METRICS[mi] if mi<9 else 'boundary_distance'
  cna.append(dict(scope=scope,length_stratum=length,cna_type='all',metric=metric,boundary_type=boundary_type,distance_bin=distance_bin,observed_value=value,ci95_low=intervals[0,mi],ci95_high=intervals[1,mi],n_patients=len(patient_ids),n_patients_with_events=int((x[:,0]>0).sum()),observed_total_cna_count=int(x[:,0].sum()),bootstrap_replicates=B,valid_bootstrap_replicates=n_valid,seed=seed,interval_method='patient-block percentile bootstrap; original event-pooled estimator' if n_valid==B else 'Not estimable: some patient-bootstrap resamples have no paired events'))
 print('CNA bootstrap complete',scope,length,flush=True)
write('tcga_cna_bootstrap_ci.tsv',cna)
np.savez_compressed(R/'tcga_cna_patient_blocks.npz',**npz)
audit=dict(seed_base=SEED,replicates=B,percentile_method='linear',snv_patients=len(seen),snv_files=len(files),snv_counts_reproduce_original=True,cna_patients=len(patient_ids),cna_aliquots=len(n_aliquots),cna_total_events=int(npz['genomewide__all_lengths'][:,0].sum()),cna_bootstrap_scopes=len(keys),cna_bootstrap_cna_type='all (all paper figures); gain/loss-specific nulls retained separately',cna_pairing_null_used=False,interpretation='Bootstrap CIs describe patient sampling of unchanged pooled estimates. Circular-shift percentiles are null reference intervals, not confidence intervals for a null mean. CNA observed median uses the original 0.01-bin histogram definition.')
(R/'bootstrap_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2),flush=True)
