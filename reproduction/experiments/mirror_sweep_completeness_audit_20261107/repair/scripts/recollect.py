"""Validate five repairs, recollect chr1, then certify the full planned grid."""
from pathlib import Path
import sys,os,csv,json,shutil,hashlib,datetime,importlib.util
ROOT=Path(str(Path(os.environ.get('DWIRF_SCRATCH_ROOT', 'results/scratch')) / 'experiments/t2t_mirror_repeat_full_genome_arm1k_20260831'))
WORK=Path(str(Path(os.environ.get('DWIRF_WORK_ROOT', 'results')) / 't2t_mirror_repeat_full_genome_arm1k_20260831'))
REPAIR=ROOT/'repair_missing_d_values'
REPO=Path(str(Path(os.environ.get('DWIRF_REPO_ROOT', '.'))))
MISSING={59540000:155,59546000:155,59554000:155,59576000:155,68802000:179}
CHROMS=[f'chr{i}' for i in range(1,23)]+['chrX','chrY']
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def save(p,d):p.write_text(json.dumps(d,indent=2)+'\n')
def write(p,rows,fields):
    with p.open('w') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=fields,lineterminator='\n',extrasaction='ignore');w.writeheader();w.writerows(rows)
def same_calls(a,b):
    fields=['raw_call_id','D','left_start','left_end','right_start','right_end','identity','score','orientation']
    return sorted(tuple(r[k] for k in fields) for r in a)==sorted(tuple(r[k] for k in fields) for r in b)
def main():
    execution=json.loads((REPAIR/'local_execution.json').read_text()) if (REPAIR/'local_execution.json').exists() else None
    assert os.environ.get('SLURM_JOB_ID') or execution,'Require batch or verified local execution provenance'
    if execution:
        assert execution['all_scanner_sources_match_TACC'] and execution['exact_fasta_matches_TACC']
    execution_id=os.environ.get('SLURM_JOB_ID') or execution['execution_id']
    target=ROOT/'mirror/chr1';before=REPAIR/'before';before.mkdir(exist_ok=True)
    for name in ['all_run_status.tsv','task_collection_summary.json','sweep_summary.json','compact_filter_summary.json']:
        p=target/name
        if p.exists() and not (before/name).exists():shutil.copyfile(p,before/name)
    for p in (target/'tables').glob('*.tsv'):
        if not (before/p.name).exists():shutil.copyfile(p,before/p.name)
    old_status=read(before/'all_run_status.tsv');expected={int(v) for v in (target/'d_values_step2000.txt').read_text().split()}
    missing=expected-{int(r['D']) for r in old_status if int(r['exit_code'])==0};assert missing==set(MISSING),missing
    assert len(old_status)==len({r['D'] for r in old_status}) and all(int(r['exit_code'])==0 for r in old_status)
    repairs=[];newcalls=[]
    for d,task in MISSING.items():
        rd=REPAIR/f'task_{task}/runs/D{d}_W1200';meta=json.loads((rd/'run_metadata.json').read_text());extra=json.loads((rd/'dw_irf_metadata.json').read_text())
        assert int(meta['exit_code'])==0 and not meta.get('soft_fail_detected',False),meta
        calls=read(rd/'parsed_calls.tsv');assert all(int(r['D'])==d and float(r['min_arm_len'])>=1000 for r in calls)
        newcalls.extend(calls)
        repairs.append(dict(D=d,runtime_seconds=meta['runtime_seconds'],exit_code=0,parsed_call_count=len(calls),hostname=meta.get('hostname',os.uname().nodename),task_id=f'repair_{task}'))
    assert len(repairs)==5
    old_keep=read(before/'all_arm1000_contained_filtered_compact.tsv');old_removed=read(before/'contained_removed_calls_compact.tsv')
    sys.path.insert(0,str(REPO.parent/'algorithms/DW-IRF/tacc'));import compact_stream_filter_existing as filt
    filt.make_plots=lambda *args,**kwargs:None
    baseline=REPAIR/'recollection_baseline';completed=REPAIR/'recollection_completed'
    for p in [baseline,completed]:p.mkdir(exist_ok=True)
    prior=old_keep+old_removed
    for p,rows in [(baseline,prior),(completed,prior+newcalls)]:
        inp=p/'input_calls.tsv';write(inp,rows,filt.FIELDS)
        sys.argv=['compact_stream_filter_existing.py','--input',str(inp),'--out-dir',str(p),'--d-values',str(target/'d_values_step2000.txt'),'--containment-engine','rtree','--containment-tolerance-bp','0','--max-summary-rows','0','--sort-memory','1G']
        assert filt.main()==0
    assert same_calls(old_keep,read(baseline/'tables/all_arm1000_contained_filtered_compact.tsv')),'Baseline reconstruction changed the kept catalogue'
    merged_status=sorted(old_status+repairs,key=lambda r:int(r['D']))
    assert {int(r['D']) for r in merged_status}==expected and len(merged_status)==len(expected)
    for name in ['sweep_summary.json','compact_filter_summary.json']:
        data=json.loads((completed/name).read_text());old=json.loads((before/name).read_text())
        original_input=old.get('input_arm_ge_1000_calls',1767)
        data.update(successful_runs=len(expected),failed_runs=0,missing_parsed_runs=0,repaired_distance_values=sorted(MISSING),repair_job_id=os.environ.get('SLURM_JOB_ID'),repair_execution_id=execution_id,repair_date_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),recollection_input_records=len(prior)+len(newcalls),recollection_original_exact_deduplicated_records=len(prior),recollection_original_raw_records=original_input,input_arm_ge_1000_calls=original_input+len(newcalls),exact_duplicates_removed=original_input+len(newcalls)-data['exact_dedup_calls'],baseline_recollection_reproduced_original_catalogue=True)
        data['outputs']={k:str(target/'tables'/Path(v).name) if v else None for k,v in data['outputs'].items()};save(completed/name,data)
    fields=['D','runtime_seconds','exit_code','parsed_call_count','hostname','task_id']
    write(REPAIR/'repair_run_status.tsv',repairs,fields);write(completed/'all_run_status.tsv',merged_status,fields)
    oldcollection=json.loads((before/'task_collection_summary.json').read_text())
    collection=dict(oldcollection);collection.update(task_files=len({r['task_id'] for r in merged_status}),completed_d_runs=len(expected),failed_d_runs=0,failed_d_values=[],coordinate_calls=int(oldcollection['coordinate_calls'])+len(newcalls),repair_rows=5,repaired_D_values=sorted(MISSING),collection_source='Saved original exact-deduplicated calls (kept plus contained-removed), augmented with independently successful five-D repair calls; baseline independently reproduced.')
    save(completed/'task_collection_summary.json',collection)
    # Publish only after scanner exits, baseline equivalence and complete statuses pass.
    for p in (completed/'tables').glob('*.tsv'):shutil.copyfile(p,target/'tables'/p.name)
    for name in ['all_run_status.tsv','task_collection_summary.json','sweep_summary.json','compact_filter_summary.json']:shutil.copyfile(completed/name,target/name)
    for c in CHROMS:
        cd=ROOT/'mirror'/c;grid={int(v) for v in (cd/'d_values_step2000.txt').read_text().split()};status=read(cd/'all_run_status.tsv')
        assert all(int(r['exit_code'])==0 for r in status)
        assert len(status)==len(grid) and {int(r['D']) for r in status}==grid,c
    certrows=[]
    for c in CHROMS:
        cd=ROOT/'mirror'/c;status=cd/'all_run_status.tsv';grid=cd/'d_values_step2000.txt'
        certrows.append(dict(chrom=c,expected_D_values=len(grid.read_text().split()),successful_D_values=sum(1 for _ in status.open())-1,failed_D_values=0,missing_D_values=0,status_sha256=sha(status),grid_sha256=sha(grid),retained_calls=sum(1 for _ in (cd/'tables/all_arm1000_contained_filtered_compact.tsv').open())-1,catalogue_sha256=sha(cd/'tables/all_arm1000_contained_filtered_compact.tsv')))
    certificate=dict(status='COMPLETE',certified_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),job_id=os.environ.get('SLURM_JOB_ID'),account=os.environ.get('SLURM_JOB_ACCOUNT'),repair_execution_id=execution_id,execution_label=execution['execution_label'] if execution else 'Vista job '+execution_id,execution_provenance=execution,assembly='T2T-CHM13v2',repeat_type='mirror',D_step=2000,expected_D_values=sum(r['expected_D_values'] for r in certrows),successful_D_values=sum(r['successful_D_values'] for r in certrows),failed_D_values=0,missing_D_values=0,repair_runs=repairs,additional_raw_repair_calls=len(newcalls),baseline_recollection_matches_original=True,rows=certrows)
    save(ROOT/'mirror/sweep_completion_certificate.json',certificate);save(REPAIR/'completion_certificate.json',certificate)
    for p in (target/'tables').glob('*.tsv'):shutil.copyfile(p,WORK/'mirror/chr1/tables'/p.name)
    for name in ['all_run_status.tsv','task_collection_summary.json','sweep_summary.json','compact_filter_summary.json']:shutil.copyfile(target/name,WORK/'mirror/chr1'/name)
    shutil.copyfile(ROOT/'mirror/sweep_completion_certificate.json',WORK/'mirror/sweep_completion_certificate.json')
    print(json.dumps(certificate,indent=2),flush=True)
if __name__=='__main__':main()
