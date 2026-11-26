import subprocess,json,time
from pathlib import Path
P=Path(__file__).resolve().parent;ROOT=P.parents[2];OLD=ROOT/'experiments/synthetic_irf_dwirf_validation_20260909';records=[]
for bg in ['random','chr21']:
 run=P/'original_trace_runs'/bg;run.mkdir(parents=True,exist_ok=True);parts=[];n=0
 with (OLD/f'inputs/{bg}.synthetic_ir_validation.fa').open() as f:
  for line in f:
   if not line.startswith('>'):
    parts.append(line.strip());n+=len(line.strip())
    if n>=350000:break
 seq=''.join(parts)[:350000];fa=run/'prefix.fa';fa.write_text('>'+bg+'\n'+'\n'.join(seq[i:i+80] for i in range(0,len(seq),80))+'\n')
 cmd=[str(P/'original_trace_source/irf_trace'),str(fa),'2','7','7','80','10','50','30000','105000','-d','-h','-ngs','-r0','-t4','0','-t5','0','-t7','120200'];t=time.monotonic()
 with (run/'stdout.txt').open('w') as out,(run/'stderr.txt').open('w') as err:r=subprocess.run(cmd,cwd=run,stdout=out,stderr=err,timeout=60)
 assert r.returncode==0;records.append(dict(background=bg,command=cmd,elapsed=time.monotonic()-t,prefix_bp=350000));print(bg,'original trace complete',flush=True)
(P/'original_trace_execution.json').write_text(json.dumps(records,indent=2)+'\n')
