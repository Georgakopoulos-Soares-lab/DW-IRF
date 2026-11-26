import os,subprocess,json,time
from pathlib import Path
P=Path(__file__).resolve().parent;ROOT=P.parents[2];OLD=ROOT/'experiments/synthetic_irf_dwirf_validation_20260909';records=[]
for bg,d,w,centers,start,end in [('random',2000,3000,'189028',94800,97200),('random',2000,600,'189028',94800,97200),('random',11000,3000,'520011,588000',264800,301300),('chr21',11000,3000,'554022',281800,284300)]:
 run=P/'trace_runs'/bg/f'D{d}_W{w}';run.mkdir(parents=True,exist_ok=True)
 env={k:v for k,v in os.environ.items() if not k.startswith('DW_IRF_')};env.update(DW_IRF_D=str(d),DW_IRF_W=str(w),DW_IRF_INTERVAL_SIZE='1200',DW_IRF_TUPLE_INDEX='3',DW_IRF_MIN_REPORT_ARM='500',DW_IRF_POST_ALIGNOUT_CONTAINMENT='1',DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS='1',DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS=str(w),DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER='1',DIAG_CENTERS=centers,DIAG_SCAN_START=str(start),DIAG_SCAN_END=str(end),DW_IRF_RUNTIME_LIMIT_SECONDS='60')
 cmd=[str(P/'trace_source/dw_irf'),str(OLD/f'inputs/{bg}.synthetic_ir_validation.fa'),'2','7','7','80','10','50','30000','105000','-d','-h','-ngs','-r0'];t=time.monotonic()
 with (run/'stdout.txt').open('w') as out,(run/'stderr.txt').open('w') as err:r=subprocess.run(cmd,env=env,cwd=run,stdout=out,stderr=err,timeout=75)
 assert r.returncode==0
 # Numeric coordinate rows must be identical to the unmodified executable.
 def coordinates(path):return [x for x in path.read_text().splitlines() if x.split() and x.split()[0].isdigit() and len(x.split())>=10]
 reference=P.parent/f'preflight/synthetic/{bg}/D{d}_W{w}/dw_irf.stdout.txt';assert coordinates(run/'stdout.txt')==coordinates(reference),(bg,d,w,'trace changed output')
 records.append(dict(command=cmd,environment={k:v for k,v in env.items() if k.startswith(('DIAG_','DW_IRF_'))},elapsed=time.monotonic()-t,coordinate_rows_identical=True));print(bg,d,w,'trace validated',flush=True)
(P/'trace_execution.json').write_text(json.dumps(records,indent=2)+'\n')
