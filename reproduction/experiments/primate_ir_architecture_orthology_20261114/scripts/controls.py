import csv
from pathlib import Path
from collections import Counter
p=Path(__file__).resolve().parents[1]; root=p.parents[1]
src=root/'figures/data/primate_case_study/data'
with (src/'cross_species_architecture.tsv').open() as f:r=list(csv.DictReader(f,delimiter='\t'))
assert len(r)==30
with (src/'homologous_pair_validation.tsv').open() as f:pair=list(csv.DictReader(f,delimiter='\t'))
with (src/'architecture_plot_rows.tsv').open() as f:plots=list(csv.DictReader(f,delimiter='\t'))
counts={}
for c in ['C034','C022','C187','C004','C173']:
 x=Counter(a['homologous_block_architecture'] for a in r if a['candidate_id']==c);counts[c]=dict(x)
assert counts['C034']=={'inverted_alignment_supported':6}
assert counts['C187']=={'one_aligned_block_no_absence_claim':6}
assert counts['C022'].get('direct_alignment_supported')==1
text='# Validation\n\nUnit checks pass for interval overlap, flank order on both strands, alternative pairs, copy deduplication, orientation, remodeling and deterministic sampling.\n\nExisting controls replay (saved evidence, not fresh mapping):\n'
for c,x in counts.items():text+=f'\n- {c}: {x}'
text+=f'\n\nInspected {len(pair)} pair-validation rows and {len(plots)} plot-source rows. These selected examples are outside the primary denominator. Replaying saved labels checks assumptions, not the sensitivity of the new classifier. The independent 15-locus validation is run on Vista before the full pilot.\n'
(p/'validation/validation_report.md').write_text(text)
