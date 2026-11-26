"""Prepare/run only saved misses, preserving the full original backgrounds.

No original files, binary, primary tables or paper figures are modified. A
current-binary W=3000 check separates changed-build behavior from added windows.
Saved scoring helpers are loaded as AST functions without importing plot code.
"""
import sys
sys.dont_write_bytecode=True
import argparse,ast,json,math,os,subprocess,time
from pathlib import Path
import pandas as pd
from common import *

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--run',action='store_true');a=ap.parse_args();setup()
 old=ROOT/'experiments/synthetic_irf_dwirf_validation_20260909'
 table=old/'results/truth_recovery_by_method.tsv';saved=pd.read_csv(table,sep='\t')
 miss=saved[(saved.method=='DW-IRF')&~saved.recovered_strict].copy();assert len(miss)==4
 miss.to_csv(EXP/'results/synthetic_previously_missed_cases.tsv',sep='\t',index=False)
 plan=[]
 for (bg,d),g in miss.groupby(['background','expected_d'],sort=True):
  meta=old/f'runs/{bg}/dwirf/D{int(d)}/run_metadata.json';cmd=json.loads(meta.read_text())['command']
  for w in [3000,600,2400]:
   run=EXP/f'preflight/synthetic/{bg}/D{int(d)}_W{w}'
   fresh=list(cmd);fresh[0]=sys.executable
   fresh[fresh.index('--W')+1]=str(w);fresh[fresh.index('--out-dir')+1]=str(run)
   fresh[fresh.index('--timeout-seconds')+1]='60'
   plan.append(dict(background=bg,D=int(d),W=w,truth_ids=list(g.truth_id),command=fresh,out_dir=str(run),source_metadata=str(meta)))
 (EXP/'metadata/synthetic_targeted_plan.json').write_text(json.dumps(dict(status='READY',saved_windows=[3000],new_windows=[600,2400],full_backgrounds_preserved=True,
      number_target_truths=4,number_runs=len(plan),timeout_each_seconds=60,maximum_total_child_seconds=60*len(plan),runs=plan),indent=2)+'\n')
 if not a.run:print('Prepared',len(plan),'runs; no recovery claim made');return
 source=old/'run_synthetic_validation.py';tree=ast.parse(source.read_text())
 names={'parse_calls','overlap_fraction','interval_union_coverage','best_match_for_truth'}
 ns={'pd':pd,'math':math,'Path':Path}
 selected=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
 assert len(selected)==len(names)
 exec(compile(ast.Module(body=selected,type_ignores=[]),str(source),'exec'),ns)
 rows=[];runmeta=[]
 for item in plan:
  out=Path(item['out_dir']);out.mkdir(parents=True,exist_ok=True);w=item['W']
  env=os.environ.copy();env.update(DW_IRF_MIN_REPORT_ARM='500',DW_IRF_POST_ALIGNOUT_CONTAINMENT='1',
   DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS='1',DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS=str(w),DW_IRF_DUP_REJECTION_CACHE_RADIUS=str(w),
   DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER='1',DW_IRF_KEEP_ALIGNIN_CANDIDATES='0',DW_IRF_KEEP_ALIGNOUT_CALLS='1',DW_IRF_KEEP_RAW_STDOUT='1')
  start=time.monotonic()
  with (out/'wrapper.stdout').open('w') as stdout,(out/'wrapper.stderr').open('w') as stderr:
   proc=subprocess.run(item['command'],cwd=ROOT,env=env,stdout=stdout,stderr=stderr,timeout=75)
  if proc.returncode:raise RuntimeError(f'Target run failed: {item["background"]}, D={item["D"]}, W={w}')
  calls=pd.DataFrame(ns['parse_calls'](out/'dw_irf.stdout.txt','DW-IRF',item['background'],f'D{item["D"]}_W{w}',500))
  for _,truth in miss[miss.truth_id.isin(item['truth_ids'])].iterrows():
   best=ns['best_match_for_truth'](truth,calls)
   rows.append(dict(truth_id=truth.truth_id,background=truth.background,D=item['D'],W=w,**best,
                    recovered_strict=best['best_min_overlap']>=.8 or best['best_truth_arm_coverage']>=.8))
  runmeta.append(dict(**item,returncode=proc.returncode,elapsed_seconds=time.monotonic()-start,scored_calls=len(calls)))
 result=pd.DataFrame(rows);result.to_csv(EXP/'results/synthetic_targeted_recovery.tsv',sep='\t',index=False,na_rep='NA')
 combined=[]
 for truth_id,g in result.groupby('truth_id'):
  combined.append(dict(truth_id=truth_id,background=g.background.iloc[0],current_W3000_recovered=bool(g.loc[g.W==3000,'recovered_strict'].any()),
                       added_windows_recovered=bool(g.loc[g.W.isin([600,2400]),'recovered_strict'].any()),
                       recovering_windows=','.join(map(str,g.loc[g.recovered_strict,'W']))))
 write_table('synthetic_targeted_combined.tsv',combined)
 manifest('synthetic',[source,table,ROOT.parent/'algorithms/DW-IRF/run_dw_irf.py',ROOT.parent/'algorithms/DW-IRF/full_source/dw_irf',
          old/'inputs/random.synthetic_ir_validation.fa',old/'inputs/chr21.synthetic_ir_validation.fa'])
 (EXP/'metadata/synthetic_execution.json').write_text(json.dumps(dict(status='PASS',runs=runmeta,
       caveat='Current binary/source hashes recorded; retained historical build identity is not established. Primary production performance is unchanged.'),indent=2)+'\n')
 print(pd.DataFrame(combined).to_string(index=False))

if __name__=='__main__':main()
