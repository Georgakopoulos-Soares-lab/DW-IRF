from pathlib import Path
import json,csv,gzip
p=Path(__file__).resolve().parents[1]
with gzip.open(p/'cohort_manifest.tsv.gz','rt') as f:r=list(csv.DictReader(f,delimiter='\t'))
spans=[]
for c,a,b in sorted((x['chrom'],int(x['left_start']),int(x['right_end'])) for x in r):
 if spans and spans[-1][0]==c and a<=spans[-1][2]:spans[-1][2]=max(spans[-1][2],b)
 else:spans.append([c,a,b])
(p/'merged_scoring_spans.bed').write_text(''.join(f'{c}\t{a}\t{b}\n' for c,a,b in spans))
print(len(spans),sum(b-a for _,a,b in spans))
