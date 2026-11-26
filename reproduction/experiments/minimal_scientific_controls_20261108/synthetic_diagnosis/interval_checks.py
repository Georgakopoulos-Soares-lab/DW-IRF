import ast,json,os,subprocess,sys,time,math
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent;ROOT=P.parents[2];OLD=ROOT/'experiments/synthetic_irf_dwirf_validation_20260909'
ns={'pd':pd,'Path':Path,'math':math};tree=ast.parse((OLD/'run_synthetic_validation.py').read_text());names={'parse_calls','overlap_fraction','interval_union_coverage','best_match_for_truth'};exec(compile(ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]),'saved_scoring','exec'),ns)
miss=pd.read_csv(P.parent/'results/synthetic_previously_missed_cases.tsv',sep='\t');rows=[];meta=[]
for (bg,d),group in miss.groupby(['background','expected_d']):
 run=P/'interval300'/bg/f'D{d}';run.mkdir(parents=True,exist_ok=True)
 cmd=[sys.executable,str(ROOT.parent/'algorithms/DW-IRF/run_dw_irf.py'),'--fasta',str(OLD/f'inputs/{bg}.synthetic_ir_validation.fa'),'--D',str(d),'--W','3000','--interval-size','300','--tuple-index','3','--out-dir',str(run),'--no-build','--timeout-seconds','60','--','2','7','7','80','10','50','30000','105000','-d','-h','-ngs','-r0']
 env={k:v for k,v in os.environ.items() if not k.startswith('DW_IRF_')};env.update(DW_IRF_MIN_REPORT_ARM='500',DW_IRF_POST_ALIGNOUT_CONTAINMENT='1',DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS='1',DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER='1',DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS='3000',DW_IRF_KEEP_ALIGNIN_CANDIDATES='1')
 t=time.monotonic()
 with (run/'wrapper.out').open('w') as out,(run/'wrapper.err').open('w') as err:r=subprocess.run(cmd,env=env,stdout=out,stderr=err,timeout=75)
 assert r.returncode==0
 calls=pd.DataFrame(ns['parse_calls'](run/'dw_irf.stdout.txt','DW-IRF',bg,'interval300',500))
 for _,truth in group.iterrows():
  b=ns['best_match_for_truth'](truth,calls);rows.append(dict(truth_id=truth.truth_id,**b,recovered=b['best_min_overlap']>=.8 or b['best_truth_arm_coverage']>=.8))
 meta.append(dict(command=cmd,environment={k:v for k,v in env.items() if k.startswith('DW_IRF_')},elapsed=time.monotonic()-t))
pd.DataFrame(rows).to_csv(P/'interval300_recovery.tsv',sep='\t',index=False);(P/'interval300_execution.json').write_text(json.dumps(meta,indent=2)+'\n');print(pd.DataFrame(rows)[['truth_id','recovered','best_min_overlap']].to_string(index=False))
