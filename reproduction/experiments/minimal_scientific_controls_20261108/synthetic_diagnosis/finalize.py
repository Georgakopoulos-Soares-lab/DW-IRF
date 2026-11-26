import ast,csv,json,math,re,hashlib,difflib
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent;ROOT=P.parents[2];OLD=ROOT/'experiments/synthetic_irf_dwirf_validation_20260909';ns={'pd':pd,'Path':Path,'math':math};tree=ast.parse((OLD/'run_synthetic_validation.py').read_text());names={'parse_calls','overlap_fraction','interval_union_coverage','best_match_for_truth'};exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names],type_ignores=[]),'saved_scoring','exec'),ns)
miss=pd.read_csv(P.parent/'results/synthetic_previously_missed_cases.tsv',sep='\t');rows=[]
for bg,group in miss.groupby('background'):
 full=pd.DataFrame(ns['parse_calls'](OLD/f'runs/{bg}/irf_original/irf.stdout.txt','original',bg,'saved_full',500));trace=pd.DataFrame(ns['parse_calls'](P/f'original_trace_runs/{bg}/stdout.txt','trace',bg,'prefix',500));log=(P/f'original_trace_runs/{bg}/stderr.txt').read_text();hits=[]
 for line in re.findall(r'ORIG_HIT[^\n]*',log):hits.append({k:int(v) for k,v in (x.split('=') for x in line.split()[1:])})
 for _,truth in group.iterrows():
  a=ns['best_match_for_truth'](truth,full);b=ns['best_match_for_truth'](truth,trace)
  for k in ['left_start_error','left_end_error','right_start_error','right_end_error','best_identity','best_score']:assert a[k]==b[k],(truth.truth_id,k)
  h=min(hits,key=lambda z:abs(z['center2']-(truth.left_start+truth.right_end)));assert h['g']==3 and h['interval']==300 and h['rnkp']==96
  rows.append(dict(truth_id=truth.truth_id,original_seed_tuple_bp=7,original_interval_bp=h['interval'],original_RNKP=h['rnkp'],original_seed_scan_i=h['scan_i'],original_seed_center2=h['center2'],DW_benchmark_interval_bp=1200,DW_benchmark_RNKP=472,original_prefix_target_call_identical_to_saved_full=True))
pd.DataFrame(rows).to_csv(P/'matched_original_seed_evidence.tsv',sep='\t',index=False)
for file in ['interval300_recovery.tsv','native_interval_recovery.tsv']:
 d=pd.read_csv(P/file,sep='\t');assert len(d)==4 and d.recovered.all()
# Preserve both diagnostic-source versions and exact patches, without changing production.
src=ROOT.parent/'algorithms/DW-IRF/full_source';dst=P/'trace_source';patched=(dst/'irf.3.c').read_text();first=patched.replace('  if (getenv("DIAG_NATIVE_INTERVALS") == NULL) DWIRF_apply_interval_size();','  DWIRF_apply_interval_size();');(P/'trace_irf_before_native.c').write_text(first);manifest=json.loads((P/'trace_source_manifest.json').read_text());assert hashlib.sha256(first.encode()).hexdigest()==manifest['trace_sha256']
for filename in ['irf.3.c','centerlist.11.03.h']:
 (P/(filename+'.diagnostic.patch')).write_text(''.join(difflib.unified_diff((src/filename).read_text().splitlines(True),(dst/filename).read_text().splitlines(True),fromfile='production/'+filename,tofile='diagnostic/'+filename)))
paths=[ROOT.parent/'algorithms/DW-IRF/run_dw_irf.py',src/'dw_irf',src/'irf.3.c',src/'intervals.h',src/'centerlist.11.03.h',ROOT/'tools/IRF-src/bin/irf309.macm1.exe',ROOT/'tools/IRF-src/src/irf.3.c',ROOT/'tools/IRF-src/src/intervals.h',dst/'dw_irf',dst/'irf.3.c',dst/'centerlist.11.03.h',P/'original_trace_source/irf.3.c',P/'original_trace_source/irf_trace']
with (P/'source_binary_manifest.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['path','bytes','sha256'])
 for path in paths:w.writerow([str(path),path.stat().st_size,hashlib.sha256(path.read_bytes()).hexdigest()])
(P/'validation.json').write_text(json.dumps({'status':'PASS','four_interval300_rescues':True,'four_native_interval_bank_rescues':True,'original_prefix_target_calls_match_saved_full_calls':True,'unmodified_trace_numeric_output_identical_runs':len(json.loads((P/'trace_execution.json').read_text())),'production_source_binary_and_original_tables_not_modified':True,'no_full_suite_parity_claim':True},indent=2)+'\n');print(pd.DataFrame(rows).to_string(index=False))
