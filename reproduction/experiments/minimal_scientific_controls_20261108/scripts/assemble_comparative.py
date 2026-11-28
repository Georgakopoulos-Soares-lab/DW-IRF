"""Assemble compact summaries; never align sequences or infer ancestral events."""
import sys
sys.dont_write_bytecode=True
import argparse,json
import pandas as pd
import numpy as np
from common import *

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--allow-partial',action='store_true');a=ap.parse_args();setup()
 coverage_path=ROOT/'figures/data/primate_comparison/data/genome_summary.tsv'
 cases_path=ROOT/'figures/data/primate_case_study/data/cross_species_architecture.tsv'
 coverage=pd.read_csv(coverage_path,sep='\t')
 cases=pd.read_csv(cases_path,sep='\t');assert len(cases)==30
 known={'inverted_alignment_supported','direct_alignment_supported','direct+inverted_alignment_supported','one_aligned_block_no_absence_claim','unresolved'}
 assert set(cases.homologous_block_architecture)<=known
 cases['paired_architecture_supported']=cases.homologous_block_architecture.isin(known-{'unresolved','one_aligned_block_no_absence_claim'})
 cases[['candidate_id','species','orthology_status','homologous_block_architecture','paired_architecture_supported','n_arm_supported_calls']].to_csv(EXP/'results/primate_selected_case_resolution.tsv',sep='\t',index=False)
 by=cases.groupby(['candidate_id','homologous_block_architecture']).size().reset_index(name='n_nonhuman_comparisons')
 by.to_csv(EXP/'results/primate_selected_case_resolution_counts.tsv',sep='\t',index=False)
 coverage.to_csv(EXP/'results/primate_genome_arm_coverage.tsv',sep='\t',index=False)
 summaries=[];histograms=[];missing=[]
 for row in coverage.itertuples():
  prefix=EXP/'results'/row.species
  p=Path(str(prefix)+'.summary.tsv');hp=Path(str(prefix)+'.histograms.tsv')
  if not p.exists() or not hp.exists():missing.append(row.species);continue
  s=pd.read_csv(p,sep='\t');h=pd.read_csv(hp,sep='\t')
  assert s.n_calls.eq(int(row.N_IRs)).all()
  # The identity=100 bin includes its upper endpoint. Preserve that fact in
  # final tables instead of inheriting the generic raw histogram header.
  h=h.rename(columns={'bin_low_inclusive':'bin_low','bin_high_exclusive':'bin_high'})
  h['upper_inclusive']=(h.metric=='identity_pct')&(h.bin==319)
  for i,x in s.iterrows():
   g=h[h.metric==x.metric].sort_values('bin');assert int(g.n_calls.sum())==int(row.N_IRs)
   cum=g.n_calls.cumsum().to_numpy();n=int(row.N_IRs)
   for q in [.25,.5,.75,.95]:
    k=int(np.searchsorted(cum,int(np.ceil(q*n))))
    s.loc[i,f'q{int(q*100):02d}_bin_low']=g.iloc[k].bin_low
    s.loc[i,f'q{int(q*100):02d}_bin_high']=g.iloc[k].bin_high
  s=s.drop(columns=['median_bin_low','median_bin_high'])
  summaries.append(s);histograms.append(h)
 if missing and not a.allow_partial:raise RuntimeError('Awaiting approved job results: '+','.join(missing))
 if summaries:
  pd.concat(summaries,ignore_index=True).to_csv(EXP/'results/primate_distribution_summary.tsv',sep='\t',index=False)
  pd.concat(histograms,ignore_index=True).to_csv(EXP/'results/primate_distribution_histograms.tsv',sep='\t',index=False)
 meta=dict(status='PARTIAL' if missing else 'PASS',missing_species=missing,
   paired_architecture_supported=int(cases.paired_architecture_supported.sum()),selected_nonhuman_comparisons=len(cases),
   architecture_counts=cases.homologous_block_architecture.value_counts().to_dict(),
   orthology_counts=cases.orthology_status.value_counts().to_dict(),
   no_ancestral_event_rates=True,repeat_family_contributions='not computed: compatible existing annotations not located in bounded project-root checks; no download or annotation rebuild',
   distribution_unit='retained catalogue calls, not independent loci or genomic bp',coverage_unit='union of arm bases / nuclear primary chromosome bp; excludes spacers',
   quantiles='inverse empirical CDF quantile-bin bounds; no exact point estimate fabricated',
   comparability_limits=['one primary assembly per species, not population replication','retained calls include overlapping representations','observed upper tails are conditional on historical search/filter settings, not certified biological maxima','historical production profiles retained; no new searches'])
 (EXP/'metadata/comparative_validation.json').write_text(json.dumps(meta,indent=2)+'\n')
 manifest('comparative_saved',[coverage_path,cases_path])
 print(json.dumps(meta,indent=2))

if __name__=='__main__':main()
