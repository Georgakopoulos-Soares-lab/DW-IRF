"""Bounded, full-background ablations of the four saved synthetic misses."""
import ast,json,os,subprocess,sys,time,hashlib,math
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent;ROOT=P.parents[2];OLD=ROOT/'experiments/synthetic_irf_dwirf_validation_20260909'
tree=ast.parse((OLD/'run_synthetic_validation.py').read_text());ns={'pd':pd,'Path':Path,'math':math}
names={'parse_calls','overlap_fraction','interval_union_coverage','best_match_for_truth'}
exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names],type_ignores=[]),'original_scoring','exec'),ns)
miss=pd.read_csv(P.parent/'results/synthetic_previously_missed_cases.tsv',sep='\t');rows=[];runs=[]
variants=[('t7_no_filters',3,False),('all_tuples_filters',0,True),('all_tuples_no_filters',0,False)]
for (bg,d),group in miss.groupby(['background','expected_d']):
 for label,tuple_index,filters in variants:
  run=P/'runs'/bg/f'D{d}_{label}';run.mkdir(parents=True,exist_ok=True)
  cmd=[sys.executable,str(ROOT.parent/'algorithms/DW-IRF/run_dw_irf.py'),'--fasta',str(OLD/f'inputs/{bg}.synthetic_ir_validation.fa'),'--D',str(d),'--W','3000','--interval-size','1200','--tuple-index',str(tuple_index),'--out-dir',str(run),'--no-build','--timeout-seconds','90','--','2','7','7','80','10','50','30000','105000','-d','-h','-ngs','-r0']
  env={k:v for k,v in os.environ.items() if not k.startswith('DW_IRF_')};env.update(DW_IRF_MIN_REPORT_ARM='500',DW_IRF_POST_ALIGNOUT_CONTAINMENT=str(int(filters)),DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS=str(int(filters)),DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER=str(int(filters)),DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS='3000',DW_IRF_DUP_REJECTION_CACHE_RADIUS='3000',DW_IRF_KEEP_ALIGNIN_CANDIDATES='1',DW_IRF_KEEP_ALIGNOUT_CALLS='1',DW_IRF_KEEP_RAW_STDOUT='1')
  start=time.monotonic()
  with (run/'wrapper.out').open('w') as out,(run/'wrapper.err').open('w') as err:r=subprocess.run(cmd,env=env,stdout=out,stderr=err,timeout=105)
  runs.append(dict(background=bg,D=int(d),variant=label,command=cmd,environment={k:v for k,v in env.items() if k.startswith('DW_IRF_')},returncode=r.returncode,elapsed=time.monotonic()-start))
  if r.returncode:raise RuntimeError(f'{label} failed')
  calls=pd.DataFrame(ns['parse_calls'](run/'dw_irf.stdout.txt','DW-IRF',bg,label,500))
  for _,truth in group.iterrows():
   best=ns['best_match_for_truth'](truth,calls);rows.append(dict(truth_id=truth.truth_id,variant=label,**best,recovered=best['best_min_overlap']>=.8 or best['best_truth_arm_coverage']>=.8))
  pd.DataFrame(rows).to_csv(P/'ablation_recovery.tsv',sep='\t',index=False)
  (P/'execution.json').write_text(json.dumps(runs,indent=2)+'\n')
  print(bg,d,label,[(x['truth_id'],x['recovered']) for x in rows[-len(group):]],flush=True)
