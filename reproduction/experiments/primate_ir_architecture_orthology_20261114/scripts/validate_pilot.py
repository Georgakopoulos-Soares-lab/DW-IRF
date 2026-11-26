from pilot import *
rows=read(P/'validation/architecture_classifications.tsv'); m=read(P/'validation/orthology_mapping.tsv')
assert len(rows)==len(m)==90 and len({(r['locus'],r['species']) for r in rows})==90
assert all(r['reciprocal']=='2' for r in m if r['confidence']=='HIGH')
assert all(r['within_target_identity'] and r['orientation'] for r in rows if r['state'].startswith('INVERTED') or r['state']=='DIRECT_PAIR')
from collections import Counter
print(Counter(r['state'] for r in rows),Counter(r['confidence'] for r in m))
assert any(r['state'].startswith('INVERTED') for r in rows)
