"""Verify all existing truths under ONE native-interval DW profile; no IRF rerun."""
import ast,concurrent.futures,csv,hashlib,json,math,os,subprocess,sys,time
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent;ROOT=P.parents[2];OLD=ROOT/'experiments/synthetic_irf_dwirf_validation_20260909';OUT=P/'consistent_recovery';OUT.mkdir(exist_ok=True)
BIN=P/'trace_source/dw_irf';scoring_source=OLD/'run_synthetic_validation.py'
ns={'pd':pd,'Path':Path,'math':math};names={'parse_calls','overlap_fraction','interval_union_coverage','best_match_for_truth','dedup_calls'};tree=ast.parse(scoring_source.read_text());exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names],type_ignores=[]),str(scoring_source),'exec'),ns)
truth=pd.concat([pd.read_csv(OLD/f'inputs/{bg}.truth.tsv',sep='\t') for bg in ['random','chr21']],ignore_index=True);assert len(truth)==384 and truth.truth_id.is_unique
frozen=dict(tuple_index=3,intervals_bp=[300,600,1200,2400],window_bp=3000,scoring_args=['2','7','7','80','10','50','30000','105000','-d','-h','-ngs','-r0'],min_arm=500,recovery_rule='original criterion: min paired arm overlap >=0.8 OR union truth-arm coverage >=0.8',max_workers=2,timeout_per_run_seconds=60,original_IRF_not_rerun=True,parameters_not_tuned_to_outcomes=True)
(OUT/'frozen_configuration.json').write_text(json.dumps(frozen,indent=2)+'\n')
prior=json.loads((P/'native_interval_execution.json').read_text());cached={}
for r in prior:
 bg=Path(r['command'][1]).name.split('.')[0];d=int(r['environment']['DW_IRF_D']);cached[bg,d]=r
jobs=[]
for bg,g in truth.groupby('background'):
 for d in sorted(g.expected_d.unique()):jobs.append((bg,int(d)))
manifest_paths=[BIN,scoring_source,*[OLD/f'inputs/{bg}.{suffix}' for bg in ['random','chr21'] for suffix in ['truth.tsv','synthetic_ir_validation.fa']]]
source_manifest=[dict(path=str(f),bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest()) for f in manifest_paths];(OUT/'input_manifest.json').write_text(json.dumps(source_manifest,indent=2)+'\n')
# The reused three full-background runs have the exact frozen profile and binary.
cert=list(csv.DictReader((P/'source_binary_manifest.tsv').open(),delimiter='\t'));assert next(r['sha256'] for r in cert if r['path']==str(BIN))==source_manifest[0]['sha256']
def run(job):
 bg,d=job;out=OUT/'runs'/bg/f'D{d}';out.mkdir(parents=True,exist_ok=True)
 if job in cached:
  r=cached[job];assert r['intervals_bp']==frozen['intervals_bp'] and r['environment']['DW_IRF_W']=='3000';output=P/f'native_intervals/{bg}/D{d}/stdout.txt';assert output.is_file();return dict(background=bg,D=d,output=str(output),reused_existing_run=True,execution=r)
 cmd=[str(BIN),str(OLD/f'inputs/{bg}.synthetic_ir_validation.fa'),*frozen['scoring_args']]
 env={k:v for k,v in os.environ.items() if not k.startswith(('DW_IRF_','DIAG_'))};env.update(DW_IRF_D=str(d),DW_IRF_W='3000',DW_IRF_INTERVAL_SIZE='1200',DW_IRF_TUPLE_INDEX='3',DW_IRF_MIN_REPORT_ARM='500',DW_IRF_POST_ALIGNOUT_CONTAINMENT='1',DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS='1',DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS='3000',DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER='1',DW_IRF_RUNTIME_LIMIT_SECONDS='60',DIAG_NATIVE_INTERVALS='1')
 t=time.monotonic()
 with (out/'stdout.txt').open('w') as stdout,(out/'stderr.txt').open('w') as stderr:r=subprocess.run(cmd,cwd=out,env=env,stdout=stdout,stderr=stderr,timeout=75)
 record=dict(background=bg,D=d,output=str(out/'stdout.txt'),reused_existing_run=False,execution=dict(command=cmd,environment={k:v for k,v in env.items() if k.startswith(('DW_IRF_','DIAG_'))},elapsed=time.monotonic()-t,returncode=r.returncode));(out/'execution.json').write_text(json.dumps(record,indent=2)+'\n')
 if r.returncode:raise RuntimeError(f'{bg} D={d} incomplete: {r.returncode}')
 return record
start=time.monotonic();records=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 for r in pool.map(run,jobs):
  records.append(r);(OUT/'execution.json').write_text(json.dumps(records,indent=2)+'\n');print(r['background'],r['D'],'reused' if r['reused_existing_run'] else 'completed',flush=True)
rows=[];calls=[]
for r in records:calls.extend(ns['parse_calls'](Path(r['output']),'DW-IRF',r['background'],f'D{r["D"]}',500))
calls=pd.DataFrame(ns['dedup_calls'](calls));calls.to_csv(OUT/'calls.tsv.gz',sep='\t',index=False,compression='gzip')
for bg,g in truth.groupby('background'):
 subset=calls[calls.background==bg]
 for _,t in g.iterrows():
  best=ns['best_match_for_truth'](t,subset);rows.append(dict(**t.to_dict(),**best,recovered_strict=best['best_min_overlap']>=.8 or best['best_truth_arm_coverage']>=.8))
scored=pd.DataFrame(rows);scored.to_csv(OUT/'truth_recovery.tsv',sep='\t',index=False,na_rep='NA');summary=scored.groupby('background').recovered_strict.agg(n='size',recovered='sum').reset_index();summary['fraction']=summary.recovered/summary.n;summary['method']='DW-IRF';summary['configuration']='native 7-mer intervals 300/600/1200/2400 bp; W=3000; original D sweep';summary.to_csv(OUT/'recovery_summary.tsv',sep='\t',index=False)
for r in source_manifest:assert hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['sha256']
(OUT/'validation.json').write_text(json.dumps(dict(status='PASS',truths_scored=len(scored),backgrounds=2,complete_D_runs=len(records),new_runs=sum(not r['reused_existing_run'] for r in records),reused_runs=sum(r['reused_existing_run'] for r in records),elapsed_seconds=time.monotonic()-start,all_inputs_and_binary_unchanged=True,all_192_in_both=bool(summary.n.eq(192).all() and summary.recovered.eq(192).all()),scope='recovery verification only; original IRF calls/runtime and historical DW benchmark not rerun or overwritten'),indent=2)+'\n');print(summary.to_string(index=False),flush=True)
