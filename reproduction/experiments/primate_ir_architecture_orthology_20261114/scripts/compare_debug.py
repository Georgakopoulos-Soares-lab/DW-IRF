import os
os.environ.setdefault('WORK','/work');os.environ.setdefault('SCRATCH','/scratch')
from pilot import *
from collections import Counter
old=P/'validation/original'
def key(x):return x['locus'],x['species']
def counts(path,col):return dict(Counter(r[col] for r in read(path)))
v=P/'validation'
print('Original:',counts(old/'architecture_classifications.tsv','state'),counts(old/'orthology_mapping.tsv','confidence'))
new=v/'corrected'
if (new/'independent.architecture_classifications.tsv').exists():
 a={key(r):r for r in read(old/'architecture_classifications.tsv')};b={key(r):r for r in read(new/'independent.architecture_classifications.tsv')};assert a.keys()==b.keys()
 write(new/'transitions.tsv',[dict(locus=k[0],species=k[1],old_state=a[k]['state'],new_state=b[k]['state'],old_reason=a[k]['reason'],new_reason=b[k]['reason']) for k in a])
 print('Corrected:',counts(new/'independent.architecture_classifications.tsv','state'),counts(new/'independent.orthology_mapping.tsv','confidence'),counts(new/'independent.architecture_classifications.tsv','reason'))
ctrl=v/'controls'
if (ctrl/'independent.architecture_classifications.tsv').exists():
 src=P.parents[1]/'experiments/primate_sv_case_study_both_20261010'
 maps={key(r):r for r in read(ctrl/'independent.orthology_mapping.tsv')}
 baseline={key(r):r for r in read(ctrl/'original.architecture_classifications.tsv')}
 rows=[]
 for r in read(ctrl/'independent.architecture_classifications.tsv'):
  k=key(r);sp=r['species']; m=maps[k];row=dict(r)
  row.update(baseline_state=baseline[k]['state'],baseline_reason=baseline[k]['reason'],new_chrom=m.get('chrom'),new_start=m.get('start'),new_end=m.get('end'),new_strand=m.get('strand'))
  if sp!='human':
   q=next(x for x in read(src/f'{sp}.orthology_windows.tsv') if x['candidate_id']==r['locus'])
   row.update(old_chrom=q['chrom'],old_start=q['window_start'],old_end=q['window_end'],old_strand=q['locus_strand'],old_architecture=q['homologous_block_architecture'])
   prior=[z for z in read(src/f'{sp}.candidate_ir_calls.tsv') if z['candidate_id']==r['locus'] and z['arm_supported']=='True']
   if prior:
    best=prior[0]
    row.update({('old_native_'+k):best[k] for k in ('left_start_0based','left_end_0based','right_start_0based','right_end_0based','spacer_len','identity_pct','orientation')})
  rows.append(row)
 write(ctrl/'comparison.tsv',rows)
 for r in rows:
  if r['locus']=='C034':print(r['species'],r['baseline_reason'],'=>',r['state'],r['reason'])
