"""Small native annotation + remote-track metadata for bounded local execution."""
import sys
sys.dont_write_bytecode=True
import json,urllib.request,platform
from experiments.phylop_conservation.scripts.settings import ROOT,EXP,OUT,CHROMS,ARCHIVE,LOCAL,require_batch,file_hash
GTF_URL='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz'
GTF_SHA='5cabe88e93064851dc6cb826efe0e8b7babf7985e73df280cfb05910d05cd023'
BW_URL='https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP17way/hg38.phyloP17way.bw'
def main():
    require_batch()
    if not LOCAL:raise RuntimeError('Use fetch_inputs.py for TACC execution')
    for d in ['inputs','python_deps','logs']:(EXP/d).mkdir(parents=True,exist_ok=True)
    p=EXP/'inputs/gencode.v49.primary_assembly.annotation.gtf.gz'
    if not p.exists():
        tmp=p.with_suffix('.gz.partial')
        with urllib.request.urlopen(GTF_URL,timeout=120) as src,tmp.open('wb') as dst:
            n=0
            while chunk:=src.read(1024*1024):
                n+=len(chunk)
                if n>100_000_000:raise RuntimeError('Unexpected annotation size; stop download')
                dst.write(chunk)
        tmp.rename(p)
    digest=file_hash(p)
    if digest!=GTF_SHA:raise RuntimeError('Pinned GENCODE checksum mismatch')
    with urllib.request.urlopen(urllib.request.Request(BW_URL,method='HEAD'),timeout=60) as r:
        info=dict(url=BW_URL,remote_bytes=int(r.headers['Content-Length']),last_modified=r.headers.get('Last-Modified'))
    info.update(annotation_path=str(p),annotation_bytes=p.stat().st_size,annotation_sha256=digest,download_cap_bytes=1_950_000_000,working_storage_cap_bytes=5_500_000_000)
    (EXP/'inputs.json').write_text(json.dumps(info,indent=2)+'\n')
    (EXP/'resolved_inputs.json').write_text(json.dumps(dict(gene_annotation=str(p),phyloP_bigwig=BW_URL),indent=2)+'\n')
    sizes={v[0]:int(v[1]) for line in (ROOT/'data/hg38/hg38.chrom.sizes').read_text().splitlines() if (v:=line.split())[0] in CHROMS}
    assert set(sizes)==set(CHROMS)
    (EXP/'hg38_chrom_sizes.json').write_text(json.dumps(sizes,indent=2)+'\n')
    plan=dict(execution='user-authorized local_bounded continuation after TACC allocation failures',temporary_work=str(EXP),source_archive=str(ARCHIVE),annotation=info,representative_processing='one chromosome at a time; discard full representative and extracted input files immediately',cpu='one compute process; BLAS/OpenMP threads=1; at most 6 network prefetch workers',score_access='indexed compressed bigWig ranges only; full track never downloaded',cleanup='delete temporary inputs, reader dependency and block cache after final validation; preserve original sweep archive',genomic_download_cap_bytes=1_950_000_000,total_download_limit_bytes=2_000_000_000,software_download_reserve_bytes=50_000_000,working_storage_cap_bytes=5_500_000_000,platform=platform.platform())
    (OUT/'metadata/local_plan.json').write_text(json.dumps(plan,indent=2)+'\n')
    (OUT/'metadata/download_manifest.json').write_text(json.dumps([dict(file=str(p),url=GTF_URL,bytes=p.stat().st_size,sha256=digest),dict(url=BW_URL,remote_file_bytes=info['remote_bytes'],mode='partial indexed HTTP ranges; byte counts and SHA256 block hashes in phylop_range_manifest.json',full_file_md5_verified=False)],indent=2)+'\n')
    print(json.dumps(plan,indent=2),flush=True)
if __name__=='__main__':main()
