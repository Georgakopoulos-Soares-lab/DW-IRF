from pathlib import Path
import pandas as pd,numpy as np
from experiments.phylop_conservation.scripts.analyze import eligible,gene_blocks,paired_stats
p=Path(__file__).resolve().parents[1]
old=p.parent/'phylop_conservation/data'
d=pd.read_csv(old/'locus_scores.tsv.gz',sep='\t')
assert len(d)==20474 and d.ir_id.is_unique
d['gene_block']=gene_blocks(d)
d['arm_mean']=(d.left_phyloP_sum.fillna(0)+d.right_phyloP_sum.fillna(0))/(d.left_scored_bases+d.right_scored_bases).replace(0,np.nan)
d['spacer_mean']=d.spacer_phyloP_sum/d.spacer_scored_bases.replace(0,np.nan)
d['delta_phyloP']=d.arm_mean-d.spacer_mean
saved=pd.read_csv(old/'paired_tests.tsv',sep='\t');out=[]
for r in saved.itertuples():
 subset=d[eligible(d,r.coverage_threshold)&(True if r.cohort=='same_gene' else d[r.cohort])]
 new=paired_stats(subset,r.cohort,r.coverage_threshold)
 for k in ['n_irs','n_gene_blocks','mean_arm_phyloP','mean_spacer_phyloP','mean_delta','mean_delta_ci95_low','mean_delta_ci95_high']:
  assert np.isclose(new[k],getattr(r,k),rtol=0,atol=1e-10),(r.cohort,k,new[k],getattr(r,k))
 out.append(new)
pd.DataFrame(out).to_csv(p/'reproduction_check.tsv',sep='\t',index=False)
d[['ir_id','chrom','left_start','left_end','right_start','right_end','gene_block','same_gene_ids','same_intron','strict_nonexonic','passes_coverage_50']].to_csv(p/'cohort_manifest.tsv.gz',sep='\t',compression='gzip',index=False)
print(pd.DataFrame(out).iloc[0][['n_irs','mean_arm_phyloP','mean_spacer_phyloP','mean_delta','mean_delta_ci95_low','mean_delta_ci95_high']])
