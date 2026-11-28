"""Baseline/final audit without modifying any existing files."""
import sys
sys.dont_write_bytecode=True
import gzip,hashlib,json,os,subprocess
from datetime import datetime,timezone
from settings import *

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4*1024**2),b''):h.update(block)
    return h.hexdigest()

def inventory():
    result={}
    # Detect new/removed/modified existing project files, not only git-tracked
    # files. Dependency installations and Git internals are never touched.
    for parent,dirs,files in os.walk(ROOT):
        parent=Path(parent)
        dirs[:]=[d for d in dirs if d not in ['.git','node_modules','__pycache__'] and parent/d not in [EXP,ROOT/'tools']]
        for name in files:
            p=parent/name
            if p.is_symlink():continue
            st=p.stat();result[str(p.relative_to(ROOT))]=[st.st_size,st.st_mtime_ns]
    return result

def snapshot():
    path=EXP/'metadata/protected_baseline.json.gz'
    if path.exists():raise RuntimeError('Baseline already exists; do not reset it')
    hashes={}
    for root in [ROOT/'figures/data',BROAD,OLD]:
        for p in sorted(root.rglob('*')):
            if p.is_file() and not p.is_symlink():hashes[str(p.relative_to(ROOT))]=digest(p)
    data=dict(created_utc=datetime.now(timezone.utc).isoformat(),stat_inventory=inventory(),protected_sha256=hashes)
    with gzip.open(path,'wt') as f:json.dump(data,f)
    status=subprocess.run(['git','status','--porcelain=v1'],cwd=ROOT,check=True,capture_output=True,text=True).stdout
    (EXP/'metadata/git_status_before.txt').write_text(status)
    print('Baselined',len(data['stat_inventory']),'existing files;',len(hashes),'protected SHA256s',flush=True)

def verify():
    with gzip.open(EXP/'metadata/protected_baseline.json.gz','rt') as f:b=json.load(f)
    now=inventory();old=b['stat_inventory']
    changed=[p for p in old if old[p]!=now.get(p)]
    added=sorted(set(now)-set(old));hash_changes=[]
    for path,h in b['protected_sha256'].items():
        p=ROOT/path
        if not p.exists() or digest(p)!=h:hash_changes.append(path)
    result=dict(existing_files_checked=len(old),protected_files_sha256_checked=len(b['protected_sha256']),existing_file_stat_changes=changed,new_files_outside_experiment=added,protected_hash_changes=hash_changes,paper_data_unchanged=not any(p.startswith('figures/data/') for p in changed+added+hash_changes),previous_experiments_unchanged=not any(p.startswith('experiments/') for p in changed+added+hash_changes),all_new_artifacts_inside_experiment=not added,no_existing_files_modified=not changed and not hash_changes)
    (EXP/'metadata/protected_files_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    assert not changed and not added and not hash_changes,result
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':
    if sys.argv[1:] == ['snapshot']:snapshot()
    elif sys.argv[1:] == ['verify']:verify()
    else:raise SystemExit('Use snapshot or verify')
