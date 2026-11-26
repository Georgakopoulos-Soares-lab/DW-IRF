import csv,re,json
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent;miss=pd.read_csv(P.parent/'results/synthetic_previously_missed_cases.tsv',sep='\t');rows=[]
for truth in miss.itertuples():
 for w in ([3000,600] if truth.truth_id=='random_ir_012' else [3000]):
  f=P/f'trace_runs/{truth.background}/D{truth.expected_d}_W{w}/stderr.txt';cs=truth.left_start+truth.right_end
  parsed=[]
  for line in f.read_text().splitlines():
   if line.startswith('DIAG_'):
    parts=line.split();z={'stage':parts[0]};z.update({k:float(v) for k,v in (part.split('=') for part in parts[1:])})
    if abs(z['center2']-cs)<=75 and truth.right_start<=z.get('i',0)<=truth.right_end:parsed.append(z)
  pre=[z for z in parsed if z['stage']=='DIAG_PRELIM'];sm=[z for z in parsed if z['stage']=='DIAG_SUM'];dom=[z for z in parsed if z['stage']=='DIAG_DOMINANT'];passed=[z for z in sm if z['pass']==1]
  rows.append(dict(truth_id=truth.truth_id,W=w,preliminary_tests=len(pre),max_preliminary_matches=max((z['im'] for z in pre),default=None),sum_threshold_tests=len(sm),max_sum_at_undominated_centers=max((z['sum'] for z in sm),default=None),RNKP=472,dominant_neighbor_failures=len(dom),full_gate_passes=len(passed)))
  if truth.truth_id=='random_ir_012':
   # Compare the identical candidate g/i/center that passes at W600.
   chosen=[z for z in parsed if int(z.get('i',0))==95734 and int(z.get('center2',0))==189025];print('EXACT W',w,chosen)
pd.DataFrame(rows).to_csv(P/'target_gate_summary.tsv',sep='\t',index=False,na_rep='NA');print(pd.DataFrame(rows).to_string(index=False))
for bg in ['random','chr21']:
 print(bg,'ORIGINAL:',[x for x in (P/f'original_trace_runs/{bg}/stderr.txt').read_text().splitlines() if x.startswith('ORIG_HIT')])
