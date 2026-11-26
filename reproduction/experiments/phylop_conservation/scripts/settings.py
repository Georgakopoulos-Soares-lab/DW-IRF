"""TACC execution or the user-authorized bounded local continuation."""
import os,json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
EXP=Path(os.environ.get('PHYLOP_WORK_DIR', Path(__file__).resolve().parents[1]))
OUT=ROOT/'experiments/phylop_conservation'
CHROMS=[f'chr{i}' for i in range(1,23)]+['chrX','chrY']
LOCAL=os.environ.get('PHYLOP_EXECUTION')=='local_bounded'
resolved=json.loads((EXP/'resolved_inputs.json').read_text()) if (EXP/'resolved_inputs.json').exists() else {}
GTF=Path(resolved.get('gene_annotation',str(EXP/'inputs/gencode.v49.primary_assembly.annotation.gtf.gz')))
BIGWIG=Path(resolved.get('phyloP_bigwig',str(EXP/'inputs/hg38.phyloP17way.bw')))
NATIVE=Path(os.environ.get('DWIRF_HG38_SHARDS', EXP/'inputs/dup_cache_only'))
ARCHIVE=Path(os.environ.get('DWIRF_HG38_COMPACT_ARCHIVE', EXP/'inputs/hg38_ir_tables_and_fai_20260828.tar.gz'))
def require_batch():
    if LOCAL:
        if not os.environ.get('PHYLOP_WORK_DIR'):raise RuntimeError('Bounded local execution requires an explicit temporary work directory.')
        return
    if os.environ.get('TACC_SYSTEM')!='vista' or not os.environ.get('SLURM_JOB_ID'):
        raise RuntimeError('Use TACC Vista Slurm, or explicitly opt into the user-authorized PHYLOP_EXECUTION=local_bounded continuation.')
def file_hash(path,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with Path(path).open('rb') as f:
        while chunk:=f.read(8*1024*1024):h.update(chunk)
    return h.hexdigest()
