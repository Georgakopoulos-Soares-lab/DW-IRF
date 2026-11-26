import ast,json,os,subprocess,time,math
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent;ROOT=P.parents[2];OLD=ROOT/'experiments/synthetic_irf_dwirf_validation_20260909';ns={'pd':pd,'Path':Path,'math':math};names={'parse_calls','overlap_fraction','interval_union_coverage','best_match_for_truth'};tree=ast.parse((OLD/'run_synthetic_validation.py').read_text());exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names],type_ignores=[]),'saved_scoring','exec'),ns)
miss=pd.read_csv(P.parent/'results/synthetic_previously_missed_cases.tsv',sep='\t');rows=[];metadata=[]
for (bg,d),group in miss.groupby(['background','expected_d']):
 run=P/'native_intervals'/bg/f'D{d}';run.mkdir(parents=True,exist_ok=True)
 env={k:v for k,v in os.environ.items() if not k.startswith('DW_IRF_')};env.update(DW_IRF_D=str(d),DW_IRF_W='3000',DW_IRF_INTERVAL_SIZE='1200',DW_IRF_TUPLE_INDEX='3',DW_IRF_MIN_REPORT_ARM='500',DW_IRF_POST_ALIGNOUT_CONTAINMENT='1',DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS='1',DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS='3000',DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER='1',DW_IRF_RUNTIME_LIMIT_SECONDS='60',DIAG_NATIVE_INTERVALS='1')
 cmd=[str(P/'trace_source/dw_irf'),str(OLD/f'inputs/{bg}.synthetic_ir_validation.fa'),'2','7','7','80','10','50','30000','105000','-d','-h','-ngs','-r0'];t=time.monotonic()
 with (run/'stdout.txt').open('w') as out,(run/'stderr.txt').open('w') as err:r=subprocess.run(cmd,env=env,cwd=run,stdout=out,stderr=err,timeout=75)
 assert r.returncode==0;calls=pd.DataFrame(ns['parse_calls'](run/'stdout.txt','DW-IRF',bg,'native_intervals',500))
 for _,truth in group.iterrows():
  b=ns['best_match_for_truth'](truth,calls);rows.append(dict(truth_id=truth.truth_id,**b,recovered=b['best_min_overlap']>=.8 or b['best_truth_arm_coverage']>=.8))
 metadata.append(dict(command=cmd,environment={k:v for k,v in env.items() if k.startswith(('DW_IRF_','DIAG_'))},elapsed=time.monotonic()-t,intervals_bp=[300,600,1200,2400]))
pd.DataFrame(rows).to_csv(P/'native_interval_recovery.tsv',sep='\t',index=False);(P/'native_interval_execution.json').write_text(json.dumps(metadata,indent=2)+'\n');print(pd.DataFrame(rows)[['truth_id','recovered','best_min_overlap']].to_string(index=False))
