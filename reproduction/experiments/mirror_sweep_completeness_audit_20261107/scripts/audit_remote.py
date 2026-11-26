"""Read-only mirror-sweep audit. Prints JSON; does not repair or recollect."""
import os
from pathlib import Path
from collections import Counter,defaultdict
import csv,json,hashlib,sys,datetime

ROOTS=[Path(str(Path(os.environ.get('DWIRF_SCRATCH_ROOT', 'results/scratch')) / 'experiments/t2t_mirror_repeat_full_genome_arm1k_20260831')),Path(str(Path(os.environ.get('DWIRF_WORK_ROOT', 'results')) / 't2t_mirror_repeat_full_genome_arm1k_20260831'))]
CHROMS=[f'chr{i}' for i in range(1,23)]+['chrX','chrY']
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
    return h.hexdigest()
def info(p):
    if not p.exists():return dict(path=str(p),exists=False)
    s=p.stat();return dict(path=str(p),exists=True,bytes=s.st_size,mtime_utc=datetime.datetime.fromtimestamp(s.st_mtime,datetime.timezone.utc).isoformat(),sha256=sha(p) if p.is_file() else None)
def read_json(p):
    try:return json.loads(p.read_text())
    except Exception as e:return dict(read_error=str(e))
def ds(p):return [int(x.strip()) for x in p.read_text().splitlines() if x.strip() and not x.startswith('#')]
def parse_status(p,expected):
    good=set();bad=set();seen=set();original=set();repaired=set();malformed=[];counts=Counter();bytask=defaultdict(lambda:dict(rows=0,success=0,failure=0,min_D=None,max_D=None));n=0
    with p.open() as f:
        for line,r in enumerate(csv.DictReader(f,delimiter='\t'),2):
            n+=1
            try:d=int(r['D']);code=int(r['exit_code'])
            except Exception:malformed.append(dict(line=line,row=r));continue
            task=str(r.get('task_id',''));counts[code]+=1;seen.add(d)
            z=bytask[task];z['rows']+=1;z['success' if code==0 else 'failure']+=1;z['min_D']=d if z['min_D'] is None else min(d,z['min_D']);z['max_D']=d if z['max_D'] is None else max(d,z['max_D'])
            if code==0:
                good.add(d)
                (repaired if 'repair' in task.lower() else original).add(d)
            else:bad.add(d)
    unresolved=expected-good
    return dict(file=info(p),rows=n,unique_seen_D=len(seen),unique_successful_D=len(good&expected),raw_failed_rows=sum(v for k,v in counts.items() if k),failed_D=sorted(bad),failed_without_success_D=sorted((bad-good)&expected),missing_status_D=sorted(expected-seen),unresolved_D=sorted(unresolved),unexpected_D=sorted(seen-expected),duplicate_D_rows=n-len(seen),malformed_rows=malformed,exit_code_counts=dict(counts),original_success_D_count=len(original&expected),repair_success_D=sorted(repaired&expected),missing_original_success_D=sorted(expected-original),by_task=dict(bytask))
def main():
    report=dict(audit_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),read_only=True,roots=[],chromosomes=[],repair_evidence=[],logs=[])
    for root in ROOTS:
        entry=dict(path=str(root),exists=root.exists(),top_level=sorted(p.name for p in root.iterdir()) if root.exists() else [])
        for rel in ['submission.json','production_plan/per_chrom_task_plan.tsv','production_plan/global_task_manifest.tsv','mirror/collector_skip_failed_manifest_summary.tsv']:
            p=root/rel;entry[rel]=dict(info=info(p),content=p.read_text() if p.is_file() and p.stat().st_size<2**20 else None)
        driver=root/'logs/multinode_driver_status.tsv'
        if driver.exists():
            rows=list(csv.DictReader(driver.open(),delimiter='\t'));entry['driver_status']=dict(info=info(driver),rows=len(rows),status_counts=dict(Counter(r.get('status','') for r in rows)),failed_rows=[r for r in rows if r.get('status')!='0'])
        report['roots'].append(entry)
    for c in CHROMS:
        grids=[root/'mirror'/c/'d_values_step2000.txt' for root in ROOTS]
        grids=[p for p in grids if p.exists()]
        expected=set(ds(grids[0])) if grids else set()
        row=dict(chrom=c,expected_grid_files=[info(p) for p in grids],expected_D_count=len(expected),grid_min=min(expected) if expected else None,grid_max=max(expected) if expected else None,grids_identical=all(set(ds(p))==expected for p in grids),status_sources=[],summaries=[],task_output_status_files=[])
        for root in ROOTS:
            rd=root/'mirror'/c
            p=rd/'all_run_status.tsv'
            if p.exists():row['status_sources'].append(parse_status(p,expected))
            for p in sorted(rd.glob('task_outputs/task_*/run_status.tsv')):
                # Usually cleaned after collection. If present, retain a separate audit.
                row['task_output_status_files'].append(parse_status(p,expected))
            for name in ['task_collection_summary.json','sweep_summary.json']:
                p=rd/name
                if p.exists():row['summaries'].append(dict(file=info(p),content=read_json(p)))
            for name in ['all_arm1000_contained_filtered_compact.tsv','all_arm1000_exact_dedup_compact.tsv']:
                p=rd/'tables'/name
                if p.exists():
                    item=dict(file=info(p),rows=max(0,sum(1 for _ in p.open())-1));row.setdefault('catalogue_tables',[]).append(item)
        report['chromosomes'].append(row)
    for root in ROOTS:
        repair=root/'repair_missing_d_values'
        if not repair.exists():continue
        for p in sorted(repair.glob('task_*_missing_d_values.txt')):report['repair_evidence'].append(dict(kind='original_repair_missing_list',file=info(p),D_values=ds(p)))
        for p in sorted(repair.glob('task_*/runs/D*/run_metadata.json')):
            rd=p.parent;parsed=rd/'parsed_calls.tsv';cnt=rd/'parsed_call_count.txt'
            report['repair_evidence'].append(dict(kind='standalone_repair_run',file=info(p),metadata=read_json(p),parsed_calls=info(parsed),parsed_call_count_text=cnt.read_text().strip() if cnt.exists() else None))
        for p in sorted((repair/'logs').glob('*.out')):
            data=p.read_bytes()[-16384:].decode(errors='replace');report['logs'].append(dict(kind='per_D_repair_log',file=info(p),tail=data))
    for root in ROOTS:
        logroot=root/'logs'
        if not logroot.exists():continue
        for p in sorted(logroot.iterdir()):
            if p.is_file() and (any(k in p.name.lower() for k in ['repair','collect']) or p.name in ['manifest-task-155.out','manifest-task-179.out']):
                report['logs'].append(dict(kind='sweep_or_collection_log',file=info(p),tail=p.read_bytes()[-32768:].decode(errors='replace')))
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
