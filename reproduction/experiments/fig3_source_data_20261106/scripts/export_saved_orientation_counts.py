"""Recover saved integer paired-event counts, without rerunning any permutations."""
from pathlib import Path
from collections import defaultdict
import csv,gzip,json,hashlib,shutil,argparse,time

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    t=time.time();a.out.mkdir(parents=True,exist_ok=True)
    counts=defaultdict(int);seen=set();files=[]
    paths=sorted((a.source/'results/raw/paired').glob('circular.*.d.tsv.gz'));assert len(paths)==240
    for path in paths:
        with gzip.open(path,'rt') as f:
            for r in csv.DictReader(f,delimiter='\t'):
                model=r['model'];iteration=int(r['iteration']);seed=int(r['seed'])
                assert (model=='observed' and iteration==0) or (model=='circular_shift_null' and 1<=iteration<=1000)
                assert seed==20260910+iteration
                orientation=r['orientation_stratum'];assert orientation in ['++','+-','-+','--','unknown']
                k=iteration,int(r['event_index']);assert k not in seen,k;seen.add(k)
                counts[iteration,int(r['callset_index']),orientation]+=1
        files.append(dict(path=str(path),bytes=path.stat().st_size,sha256=sha(path)))
    # Stats rows prove completion even if a particular iteration has no paired hits.
    complete=set()
    for path in sorted((a.source/'results/raw/paired').glob('circular.*.stats.tsv')):
        with path.open() as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if r['orientation_stratum']!='all' or r['model']!='circular_shift_null':continue
                k=int(r['iteration']),r['chrom'];assert k not in complete;complete.add(k)
    assert len(complete)==1000*24
    with gzip.open(a.out/'orientation_callset_paired_counts.tsv.gz','wt') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['iteration','callset_index','orientation','paired_events'])
        for (iteration,callset,orientation),n in sorted(counts.items()):w.writerow([iteration,callset,orientation,n])
    src=a.source/'derived/callsets.tsv';shutil.copyfile(src,a.out/'callsets.tsv')
    files.append(dict(path=str(src),bytes=src.stat().st_size,sha256=sha(src)))
    metadata=dict(status='PASS',source=str(a.source),new_permutations=0,new_IR_scans=0,null_iterations=1000,null_chromosome_iteration_rows_verified=len(complete),duplicate_event_iteration_records=0,total_positive_event_iteration_records=len(seen),sparse_callset_orientation_records=len(counts),files=files,callsets_sha256=sha(a.out/'callsets.tsv'),counts_sha256=sha(a.out/'orientation_callset_paired_counts.tsv.gz'),elapsed_seconds=time.time()-t)
    (a.out/'export_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print(json.dumps({k:v for k,v in metadata.items() if k!='files'},indent=2))
if __name__=='__main__':main()
