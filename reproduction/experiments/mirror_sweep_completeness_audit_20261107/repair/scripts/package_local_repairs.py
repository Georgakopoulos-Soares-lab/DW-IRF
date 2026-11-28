"""Validate and package five same-source native runs for TACC recollection."""
from pathlib import Path
import json,csv,hashlib,tarfile,platform,subprocess,datetime,os
BASE=Path(__file__).resolve().parents[1]
TARGETS={59540000:155,59546000:155,59554000:155,59576000:155,68802000:179}
def main():
    if 'DWIRF_MIRROR_REPAIR_ROOT' not in os.environ:
        raise SystemExit('Set DWIRF_MIRROR_REPAIR_ROOT to the staged historical repair workspace')
    workspace = Path(os.environ['DWIRF_MIRROR_REPAIR_ROOT'])
    run = workspace / 'repair_missing_d_values'
    software_root = Path(os.environ.get('DWIRF_SOFTWARE_ROOT', workspace / 'code'))
    remote=json.loads((BASE/'metadata/remote_scanner_sources.json').read_text())
    local=json.loads((BASE/'metadata/local_scanner_sources.json').read_text())
    assert local==remote['sources']
    assert hashlib.sha256((workspace/'chr1.hs1.fa').read_bytes()).hexdigest()==remote['fasta_sha256']
    records=[]
    for d,task in TARGETS.items():
        p=run/f'task_{task}/runs/D{d}_W1200'
        x=json.loads((p/'run_metadata.json').read_text())
        assert x['D']==d and x['W']==1200 and x['interval_size']==1200 and x['tuple_index']==3 and x['exit_code']==0
        assert x['command'].endswith('2 7 7 80 10 50 -d -h -ngs -r0 -mr')
        assert (run/f'task_{task}/run_markers/D{d}_W1200.COMPLETE').exists()
        with (p/'shared_ir_cache_stats.tsv').open() as f:
            stats=list(csv.DictReader(f,delimiter='\t'))
        assert all(int(s.get('shared_mmap_overflow_count',0))==0 for s in stats)
        with (p/'parsed_calls.tsv').open() as f:n=len(list(csv.DictReader(f,delimiter='\t')))
        records.append(dict(D=d,exit_code=x['exit_code'],runtime_seconds=x['runtime_seconds'],parsed_calls=n,hostname=x['hostname']))
    execution=dict(execution_id='mirror-five-D-local-20261107',execution_label='five verified-source local native reruns, followed by TACC recollection',
                   finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),platform=platform.platform(),
                   all_scanner_sources_match_TACC=True,exact_fasta_matches_TACC=True,scanner_sources=local,
                   fasta_sha256=remote['fasta_sha256'],fasta_bytes=remote['fasta_bytes'],new_reference_download_bytes=0,
                   native_binary_sha256=hashlib.sha256((software_root/'algorithms/DW-IRF/full_source/dw_irf').read_bytes()).hexdigest(),
                   compiler=subprocess.check_output(['cc','--version'],text=True).strip(),
                   cancelled_pending_TACC_job='1128609',cancelled_job_compute_used_seconds=0,runs=records)
    (run/'local_execution.json').write_text(json.dumps(execution,indent=2)+'\n')
    (BASE/'metadata/local_execution.json').write_text(json.dumps(execution,indent=2)+'\n')
    target=BASE/'outputs/local_repair_outputs.tar.gz';target.parent.mkdir(exist_ok=True)
    with tarfile.open(target,'w:gz') as tf:
        for name in ['task_155','task_179','logs','local_execution.json']:
            tf.add(run/name,arcname=name)
    print(json.dumps(dict(successful_runs=len(records),raw_calls=sum(x['parsed_calls'] for x in records),runtime_seconds=sum(x['runtime_seconds'] for x in records),archive_bytes=target.stat().st_size),indent=2))
if __name__=='__main__':main()
