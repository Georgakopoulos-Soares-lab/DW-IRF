import gzip,shutil,subprocess
from common import EXP,GEOM,SIZES
with (EXP/'results/l1_saved_pair_reconciliation.tsv').open('w') as h:
    p=subprocess.Popen([str(EXP/'data/reconcile_saved_pairs'),str(EXP/'config/l1_labels.txt')],stdin=subprocess.PIPE,stdout=h)
    for chrom in SIZES:
        with gzip.open(GEOM/f'results/loci_80/representatives_by_chrom/{chrom}.locus80_representatives.tsv.gz','rb') as f:shutil.copyfileobj(f,p.stdin)
    p.stdin.close();assert p.wait()==0
