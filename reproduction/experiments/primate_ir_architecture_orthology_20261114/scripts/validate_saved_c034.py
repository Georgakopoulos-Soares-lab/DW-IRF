from pilot import *
src=root/'experiments/primate_sv_case_study_both_20261010'
out=P/'debug_controls'; rows=[]
for sp in species:
 r=next(r for r in read(src/f'{sp}.candidate_ir_calls.tsv') if r['candidate_id']=='C034' and r['arm_supported']=='True')
 ref=TwoBit(next((root/'data/t2t_primates_primary'/sp).glob('*.2bit')));m=ref.metadata(r['chrom'])
 fs=[]
 for side in ('left','right'):
  p=out/f'{sp}.C034.old.{side}.fa';fs.append(p)
  with p.open('wb') as h:fa(h,side,ref.sequence_chunk(m,int(r[side+'_start_0based']),int(r[side+'_end_0based'])))
 f=out/f'{sp}.C034.old.pair.paf';align(fs[0],fs[1],f,1)
 hits=paf(f)['right'];good=[h for h in hits if h[3]=='-' and h[4]>=.65 and h[5]>=.8 and (h[2]-h[1])/(int(r['left_end_0based'])-int(r['left_start_0based']))>=.65]
 rows.append(dict(species=sp,validated_inverted=bool(good),identity=max((h[5] for h in good),default=''),coverage=max((h[4] for h in good),default='')))
write(out/'C034_saved_pair_validation.tsv',rows)
