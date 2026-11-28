"""Search tabular headers and protect all existing project files."""
import sys
sys.dont_write_bytecode=True
from settings import *
import gzip,hashlib,json,re

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(4*1024**2),b''):h.update(block)
    return h.hexdigest()
def inventory():
    result={}
    for parent,dirs,files in os.walk(ROOT):
        parent=Path(parent);dirs[:]=[d for d in dirs if d not in ['.git','__pycache__','node_modules'] and parent/d not in [EXP,ROOT/'tools']]
        for name in files:
            p=parent/name
            if p.is_symlink():continue
            st=p.stat();result[str(p.relative_to(ROOT))]=[st.st_size,st.st_mtime_ns]
    return result
def snapshot():
    path=EXP/'metadata/protected_baseline.json.gz'
    assert not path.exists(),'Never reset the baseline'
    records=inventory();hashes={str(p.relative_to(ROOT)):sha(p) for p in (ROOT/'figures/data').rglob('*') if p.is_file()}
    with gzip.open(path,'wt') as f:json.dump(dict(stat_inventory=records,paper_data_sha256=hashes),f)
    matches=[];count=0;failures=[]
    for rel in records:
        p=ROOT/rel
        if not rel.lower().endswith(('.tsv','.csv','.tsv.gz','.csv.gz')):continue
        try:
            opener=gzip.open if rel.endswith('.gz') else open
            with opener(p,'rt',errors='replace') as f:header=f.readline(65536)
            count+=1
            if re.search(r'gene.?age|phylostrat|evolutionary.age|age.class|phylostr',header,re.I):matches.append(dict(path=rel,header=header))
        except Exception as e:failures.append(dict(path=rel,error=str(e)))
    (EXP/'metadata/prior_header_search.json').write_text(json.dumps(dict(tabular_headers_examined=count,matches=matches,read_failures=failures),indent=2)+'\n')
    print('Protected',len(records),'existing files and',len(hashes),'paper_data hashes; searched',count,'tabular headers; matches:',len(matches),flush=True)
def verify():
    with gzip.open(EXP/'metadata/protected_baseline.json.gz','rt') as f:b=json.load(f)
    now=inventory();old=b['stat_inventory'];changed=[p for p in old if now.get(p)!=old[p]];added=sorted(set(now)-set(old))
    bad=[rel for rel,h in b['paper_data_sha256'].items() if not (ROOT/rel).is_file() or sha(ROOT/rel)!=h]
    data=dict(existing_files_checked=len(old),existing_file_changes=changed,new_files_outside_experiment=added,paper_data_hash_changes=bad,paper_data_unchanged=not bad and not any(p.startswith('figures/data/') for p in changed+added),previous_experiments_unchanged=not any(p.startswith('experiments/') for p in changed+added),all_writes_confined_to_experiment=not changed and not added and not bad)
    (EXP/'metadata/protected_files_validation.json').write_text(json.dumps(data,indent=2)+'\n');assert not changed and not added and not bad,data
    print(json.dumps(data,indent=2),flush=True)
if __name__=='__main__':
    {'snapshot':snapshot,'verify':verify}[sys.argv[1]]()
