"""Run the compiled chromosome queries, retaining compressed per-arm and per-pair evidence."""
import gzip
import json
import subprocess
import shutil
from common import EXP, GEOM, SIZES, CS, LABELS

(EXP / 'config/l1_labels.txt').write_text('\n'.join(LABELS)+'\n')
out = EXP / 'data/architecture'
out.mkdir(exist_ok=True)
for chrom in SIZES:
    prefix = out / chrom
    if prefix.with_suffix('.arms.tsv.gz').exists() and prefix.with_suffix('.pairs.tsv.gz').exists():
        continue
    source = GEOM / f'results/loci_80/representatives_by_chrom/{chrom}.locus80_representatives.tsv.gz'
    command = [str(EXP/'data/arm_architecture'), str(EXP/f'data/repeat_blocks/{chrom}.tsv'), str(EXP/'config/l1_labels.txt'), chrom, str(GEOM/f'annotations/sedef_by_chrom/{chrom}.sedef.blocks.bed'), str(CS), str(prefix)]
    proc = subprocess.Popen(command, stdin=subprocess.PIPE)
    with gzip.open(source,'rb') as stream:
        shutil.copyfileobj(stream, proc.stdin)
    proc.stdin.close()
    assert proc.wait() == 0
    for kind in ['arms','pairs']:
        raw = prefix.with_suffix(f'.{kind}.tsv')
        with raw.open('rb') as f, gzip.open(str(raw)+'.gz','wb',compresslevel=3) as h:
            while chunk := f.read(1024*1024):
                h.write(chunk)
        raw.unlink()
