"""TACC-only discovery/download, completed before genomic processing."""
import sys
sys.dont_write_bytecode=True
import os,json,gzip,socket,time,urllib.request
from pathlib import Path
from experiments.phylop_conservation.scripts.settings import ROOT,EXP,OUT,NATIVE,ARCHIVE,CHROMS,require_batch,file_hash
BW_URL='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP17way/hg38.phyloP17way.bw'
GTF_URL='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz'
def search():
    roots=[Path(root) for root in os.environ.get('PHYLOP_INPUT_ROOTS', '').split(os.pathsep) if root]
    matches=[];errors=[];n=0
    def error(e):errors.append(str(e))
    for root in roots:
        for directory,dirs,files in os.walk(root,onerror=error,followlinks=False):
            dirs[:]=[d for d in dirs if d not in ('.git','node_modules','__pycache__','.npm','.vscode-server')]
            for name in files:
                n+=1;lower=name.lower()
                if 'phylop' in lower or lower.endswith(('.gtf','.gtf.gz','.gff','.gff.gz','.gff3','.gff3.gz')):matches.append(str(Path(directory)/name))
    return dict(roots=list(map(str,roots)),files_examined=n,matches=sorted(matches),errors=errors,completed=True)
def native_gtf(path):
    lower=path.lower()
    if not lower.endswith(('.gtf','.gtf.gz')) or 'basic' in lower:return False
    try:
        p=Path(path)
        with (gzip.open(p,'rt') if lower.endswith('.gz') else p.open()) as f:header=''.join(next(f,'') for _ in range(30))
        return 'GRCh38' in header or 'hg38' in header
    except (OSError,UnicodeError):return False
def download(url,p):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);tmp=p.with_suffix(p.suffix+'.partial')
    with urllib.request.urlopen(urllib.request.Request(url,method='HEAD'),timeout=120) as r:expected=int(r.headers['Content-Length']) if r.headers.get('Content-Length') else None
    print('Downloading to TACC',url,'bytes',expected,flush=True)
    with urllib.request.urlopen(url,timeout=180) as r,tmp.open('wb') as f:
        total=0;last=time.monotonic()
        while chunk:=r.read(8*1024*1024):
            f.write(chunk);total+=len(chunk)
            if time.monotonic()-last>30:print('Downloaded',total,'/',expected,'bytes',flush=True);last=time.monotonic()
    if expected is not None and total!=expected:raise RuntimeError('Incomplete external input: '+str(p))
    tmp.rename(p)
def main():
    require_batch();EXP.mkdir(parents=True,exist_ok=True)
    for name in ['inputs','logs','scores','representatives','source_tables']:(EXP/name).mkdir(exist_ok=True)
    for name in ['data','metadata','plots']:(OUT/name).mkdir(parents=True,exist_ok=True)
    discovery=EXP/'input_discovery.json'
    if discovery.exists():found=json.loads(discovery.read_text())
    else:
        print('Searching existing TACC project/user storage for phyloP and native annotations',flush=True)
        found=search();discovery.write_text(json.dumps(found,indent=2)+'\n')
    print('Search complete:',found['files_examined'],'files;',len(found['matches']),'candidate inputs;',len(found['errors']),'search errors',flush=True)
    candidates=[p for p in found['matches'] if 'phylop17way' in Path(p).name.lower() and p.lower().endswith(('.bw','.bigwig')) and Path(p).is_file()]
    annotations=[p for p in found['matches'] if native_gtf(p)]
    bw=Path(sorted(candidates)[0]) if candidates else EXP/'inputs/hg38.phyloP17way.bw'
    gtf=Path(sorted(annotations,key=lambda p:('gencode.v49' not in p,p))[0]) if annotations else EXP/'inputs/gencode.v49.primary_assembly.annotation.gtf.gz'
    missing=[c for c in [f'chr{i}' for i in range(1,23)]+['chrX','chrY'] if not (NATIVE/c/'tables/all_arm1000_contained_filtered_compact.tsv').exists()]
    if missing:raise RuntimeError('Missing native hg38 input tables: '+','.join(missing))
    plan=dict(host=socket.gethostname(),tacc_system=os.environ.get('TACC_SYSTEM'),slurm_job_id=os.environ.get('SLURM_JOB_ID'),repository=str(ROOT),work_directory=str(EXP),native_hg38_ir_table_pattern=str(NATIVE/'{chrom}/tables/all_arm1000_contained_filtered_compact.tsv'),native_hg38_archive=str(ARCHIVE),gene_annotation=str(gtf),gene_annotation_existed=gtf.exists(),gene_annotation_candidates=annotations,phyloP_bigwig=str(bw),phyloP_existed=bw.exists(),phyloP_candidates=candidates,phyloP_url=BW_URL,phyloP_track='hg38 17-way primate phyloP',search=found,execution='all downloads, intersections, representative filtering, scoring and statistics in this Slurm allocation; no full bedGraph conversion',latest_user_instruction='Use TACC and UCSC phyloP17way; supersedes earlier 100-way choice and authorizes full track download on TACC if absent')
    # Record all chosen paths BEFORE downloads or genomic processing.
    (OUT/'metadata/tacc_preflight.json').write_text(json.dumps(plan,indent=2)+'\n')
    (EXP/'resolved_inputs.json').write_text(json.dumps(dict(gene_annotation=str(gtf),phyloP_bigwig=str(bw)),indent=2)+'\n')
    if not gtf.exists():download(GTF_URL,gtf)
    if not bw.exists():download(BW_URL,bw)
    sizes=ROOT/'data/hg38/hg38.chrom.sizes'
    if not sizes.exists():
        sizes=EXP/'inputs/hg38.chrom.sizes'
        if not sizes.exists():download('https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes',sizes)
    chrom_sizes={v[0]:int(v[1]) for line in sizes.read_text().splitlines() if (v:=line.split())[0] in CHROMS}
    assert set(chrom_sizes)==set(CHROMS)
    (EXP/'hg38_chrom_sizes.json').write_text(json.dumps(chrom_sizes,indent=2)+'\n')
    checksum_url=BW_URL.rsplit('/',1)[0]+'/md5sum.txt'
    with urllib.request.urlopen(checksum_url,timeout=60) as r:checksums=r.read().decode()
    expected=next(line.split()[0] for line in checksums.splitlines() if Path(line.split()[-1].lstrip('*')).name=='hg38.phyloP17way.bw')
    actual=file_hash(bw,'md5')
    if actual!=expected:raise RuntimeError('Official UCSC phyloP17way MD5 mismatch')
    rows=[dict(file=str(bw),url=BW_URL,bytes=bw.stat().st_size,md5=actual,official_md5=expected,reused=bool(candidates)),dict(file=str(gtf),url=GTF_URL if not annotations else 'existing native GRCh38 comprehensive GTF',bytes=gtf.stat().st_size,sha256=file_hash(gtf),reused=bool(annotations))]
    (OUT/'metadata/download_manifest.json').write_text(json.dumps(rows,indent=2)+'\n')
    print('Inputs ready; UCSC checksum verified',flush=True)
if __name__=='__main__':main()
