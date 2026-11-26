"""Extract exact RepeatMasker fragments from an existing CHM13 bigBed, chromosome by chromosome."""
import csv
import hashlib
import json
import subprocess
from collections import defaultdict
from common import EXP, GEOM, ROOT, SIZES, merge

out = EXP / 'data/repeat_blocks'
out.mkdir(exist_ok=True)
for chrom in SIZES:
    target = out / f'{chrom}.tsv'
    if target.exists():
        continue
    command = [str(GEOM / 'annotations/bigBedToBed.macOSX.arm64'), f'-chrom={chrom}', str(GEOM / 'annotations/chm13v2.0_rmsk.bb'), 'stdout']
    proc = subprocess.Popen(command, stdout=subprocess.PIPE, text=True)
    count = 0
    with target.with_suffix('.tmp').open('w') as h:
        for record, line in enumerate(proc.stdout):
            fields = line.rstrip('\n').split('\t')
            groups = defaultdict(list)
            for segment in fields[13].strip().split(','):
                z = segment.split()
                if len(z) == 16 and z[-1] == '*':
                    z.pop()
                assert len(z) == 15
                start, end = int(z[5])-1, int(z[6])
                assert z[4] == chrom and int(fields[1]) <= start < end <= int(fields[2]) <= SIZES[chrom]
                family = z[10].split('/')[-1]
                groups[z[9], family, z[8], z[14]].append((start, end))
            for (label, family, strand, original_id), blocks in groups.items():
                copy_id = f'{record}:{original_id}:{label}:{strand}'
                for start, end in merge(blocks):
                    h.write(f'{start}\t{end}\t{label}\t{family}\t{strand}\t{copy_id}\n')
                    count += 1
    assert proc.wait() == 0
    target.with_suffix('.tmp').rename(target)
    print(chrom, count, flush=True)
