"""Write the report from the validated conservation results."""
import sys
sys.dont_write_bytecode=True
import json,socket,os,datetime
import pandas as pd
from experiments.phylop_conservation.scripts.settings import ROOT,EXP,OUT,LOCAL,require_batch

def number(x):
    if pd.isna(x):return 'NA'
    if x==0:return '<1e-300'
    return f'{x:.3g}'
def main():
    require_batch()
    c=json.loads((OUT/'metadata/context_summary.json').read_text())
    t=pd.read_csv(OUT/'data/paired_tests.tsv',sep='\t')
    flow=pd.read_csv(OUT/'data/cohort_flow.tsv',sep='\t')
    primary=t[(t.cohort=='same_gene')&(t.coverage_threshold==.5)].iloc[0]
    strict=t[(t.cohort=='strict_nonexonic')&(t.coverage_threshold==.5)].iloc[0]
    intro=('The final analysis used the user-authorized bounded local continuation after TACC allocations were exhausted. Only indexed regional byte ranges were fetched from the UCSC hg38 **17-way primate phyloP** bigWig; the full track was not downloaded. Temporary inputs and range-cache blocks are removed after validation.' if LOCAL else 'All final genomic processing, downloads and statistics ran inside a TACC Vista Slurm allocation using UCSC hg38 **17-way primate phyloP**.')+' No all-IR arm-versus-spacer statistical test was run. Preliminary 100-way scores were not used.'
    direction='lower' if primary.mean_delta<0 else 'higher'
    finding=f'At ≥50% coverage in each region, **IR arms have {direction} mean phyloP than their own spacers**: mean paired difference {primary.mean_delta:.5f} (95% gene-block bootstrap CI {primary.mean_delta_ci95_low:.5f} to {primary.mean_delta_ci95_high:.5f}; {primary.n_irs:,} IRs across {primary.n_gene_blocks:,} gene blocks). Arm and spacer means are {primary.mean_arm_phyloP:.5f} and {primary.mean_spacer_phyloP:.5f}, respectively.'
    stable=(t.mean_delta_ci95_high<0).all() if primary.mean_delta<0 else (t.mean_delta_ci95_low>0).all()
    if stable:finding+=' All nine cohort/coverage comparisons have the same direction and confidence intervals excluding zero.'
    finding+=f' In the strict non-exonic subset, mean delta is {strict.mean_delta:.5f} (95% CI {strict.mean_delta_ci95_low:.5f} to {strict.mean_delta_ci95_high:.5f}; {strict.n_irs:,} IRs).'
    lines=['# Same-gene IR arm–spacer phyloP analysis','',
      intro,'',
      finding,'',
      '## Cohort and coordinate definitions','',
      '- Source: completed native hg38 DW-IRF catalogue, both arms at least 1 kb; no IRF rerun.',
      '- Representatives: greedy descending alignment score, descending total arm length, then fixed call ID; collapse only if both corresponding arms each have at least 80% reciprocal overlap. Selection precedes gene context and never uses phyloP values or coverage.',
      '- Coordinates in the saved tables are 0-based half-open. Each native inclusive arm start is reduced by one; ends are unchanged. Spacer = [left_end, right_start).',
      '- SAME-GENE: both complete arms and the entire spacer explicitly contained within one annotated continuous gene span. Different-gene-only and one-genic-arm cases are excluded.',
      '- SAME-INTRON: entire IR span contained within at least one intron of one annotated transcript of a containing gene. A different isoform can still annotate an exon in that span.',
      '- STRICT NON-EXONIC: the entire IR span overlaps zero bases of the union of all annotated exons for a qualifying containing gene. Every valid gene/transcript assignment is retained. A locus enters a subset if at least one of its containing genes qualifies; qualifying gene IDs are explicit. The display gene is chosen by shortest containing gene span, then gene ID.',
      '- Each IR is counted once, including multi-gene/multi-transcript assignments. These are representatives under a geometry rule, not a guarantee of complete locus independence.','',
      '## Counts','',
      '| Step | IR loci/calls |','|---|---:|']
    for key,label in [('retained_calls','Retained hg38 IR calls'),('representative_irs','Representative hg38 IRs'),('both_arms_in_any_genes','Both arms fully contained in any genes'),('both_arms_different_genes_only','Both arms genic, only different genes'),('one_arm_contained_in_gene','Only one arm contained in a gene'),('same_gene_irs','Both arms in the same gene; spacer verified'),('same_intron_irs','Same intron'),('strict_nonexonic_irs','Strict non-exonic')]:lines.append(f'| {label} | {c[key]:,} |')
    lines+=['','| Minimum coverage in **each** of L, R, spacer | Same gene | Same intron | Strict non-exonic |','|---|---:|---:|---:|']
    for threshold in [.5,.8,.9]:
        rows=t[t.coverage_threshold==threshold].set_index('cohort')
        lines.append(f'| {int(threshold*100)}% | '+ ' | '.join(f"{int(rows.loc[k,'n_irs']):,}" for k in ['same_gene','same_intron','strict_nonexonic'])+' |')
    lines+=['','## Paired conservation result','',
      'For each eligible IR, arm_mean = (left_sum + right_sum) / (left_scored_bases + right_scored_bases); spacer_mean = spacer_sum / spacer_scored_bases; delta = arm_mean − spacer_mean. Missing bases contribute to neither sum nor denominator; scored zeroes are valid. Zero-coverage means are NA. Eligibility uses all three separate coverage fractions, never combined-arm coverage.','',
      'The primary test is two-sided paired Wilcoxon on the per-IR deltas in SAME-GENE loci at 50% coverage. SAME-INTRON is secondary; strict non-exonic and 80%/90% coverage comparisons are sensitivity analyses. Sign tests and rank-biserial effects are also retained. Sensitivity P values are unadjusted correlated checks, not independent discoveries.','',
      'Numerical P values that underflow to zero are flagged in the TSV and reported as <1e-300, never interpreted as an exact zero probability.','',
      'Reported mean deltas give equal weight to each IR. The 95% confidence intervals use 10,000 whole-gene-block bootstrap resamples: genes sharing a qualifying IR are linked into a block, and all IRs in a sampled block are retained together. Blocks are defined from the context cohort before coverage filtering. This addresses within-gene correlation; broader genomic dependence may remain. A gene-balanced paired sensitivity first averages deltas within each gene block, then tests those block means.','',
      '| Cohort | Coverage | IRs | Gene blocks | Mean delta [95% CI] | Median delta | Paired Wilcoxon P | Gene-balanced P |',
      '|---|---:|---:|---:|---|---:|---:|---:|']
    for r in t.itertuples():lines.append(f'| {r.cohort} | {int(r.coverage_threshold*100)}% | {r.n_irs:,} | {r.n_gene_blocks:,} | {r.mean_delta:.5f} [{r.mean_delta_ci95_low:.5f}, {r.mean_delta_ci95_high:.5f}] | {r.median_delta:.5f} | {number(r.wilcoxon_two_sided_p)} | {number(r.gene_balanced_wilcoxon_two_sided_p)} |')
    lines+=['','## Interpretation limits','',
      'The direction and magnitude must be assessed in the cleaner intronic/non-exonic subsets and across coverage thresholds. Gene bodies can contain exons in the spacer or arms; the same-gene comparison alone does not isolate intronic selection. phyloP gaps and score availability in duplicated/repetitive sequence can affect which IRs pass. Neither a positive nor a negative arm–spacer difference by itself proves an IR-specific selective mechanism or establishes causality.','',
      'The 17-way track uses human plus 16 other primates and its documented historical assemblies. It is not a recomputation on the seven assemblies used in the separate IR sweep/case study.','',
      '## Files and figures','',
      '- `data/locus_scores.tsv.gz`: all same-gene IRs, per-region sums/counts/coverage, NA means, paired deltas and threshold eligibility.',
      '- `data/gene_assignments.tsv.gz`: every containing gene, gene span/name/strand and intron/transcript evidence; strict exon-union checks.',
      '- `data/annotation_subset.json.gz`: the relevant gene models, all-isoform exon unions and transcript introns, retained so context checks can be audited after temporary inputs are deleted.',
      '- `data/cohort_flow.tsv`, `coverage_filters.tsv`, `context_counts_by_chromosome.tsv`: counts and exclusions.',
      '- `data/paired_tests.tsv`, `by_chromosome.tsv`: all eligible-cohort tests and descriptive chromosome effects.',
      '- `data/independent_score_validation.tsv`: a second exact interval-statistics code path checks sums and scored-base coverage.',
      '- `plots/arm_vs_spacer.{png,pdf}`: same-gene paired score density and per-IR delta distributions at 50% coverage.',
      '- `plots/coverage_sensitivity.{png,pdf}`: equal-weight mean IR deltas with gene-block bootstrap CIs.',
      '- `plots/coverage_and_counts.{png,pdf}`: separate arm/spacer coverage distributions and eligible counts.',
      '- `metadata/local_plan.json` and `metadata/regional_transfer_plan.json`: bounded local execution and exact required byte-range transfer plan.' if LOCAL else '- `metadata/tacc_preflight.json`: paths and existence checks recorded before processing.',
      '- `metadata/phylop_range_manifest.json` records byte counts and SHA256 checksums of regional blocks. `metadata/cleanup.json` records temporary-data removal. `scripts/run_local.sh` reproduces the bounded local analysis.' if LOCAL else '- Large inputs remain in external TACC storage. `scripts/submit_vista.slurm` reproduces the batch analysis.','',
      'Sources: [UCSC hg38 17-way phyloP](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP17way/), [GENCODE release 49](https://www.gencodegenes.org/human/release_49.html).']
    (OUT/'summary.md').write_text('\n'.join(lines)+'\n')
    execution=dict(completed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),host=socket.gethostname(),slurm_job_id=os.environ.get('SLURM_JOB_ID'),tacc_system=os.environ.get('TACC_SYSTEM'),repository=str(ROOT),temporary_work=str(EXP),execution_mode='user-authorized local_bounded' if LOCAL else 'TACC Slurm',all_final_genomic_processing_on_tacc=not LOCAL,all_ir_comparison_performed=False,primary_cohort='same_gene',coverage_thresholds=[.5,.8,.9],track='hg38 phyloP17way')
    (OUT/'metadata/execution.json').write_text(json.dumps(execution,indent=2)+'\n')
    (OUT/'README.md').write_text('# Same-gene IR conservation analysis\n\nCompleted using hg38 phyloP17way. See [summary.md](summary.md) for cohort counts, paired tests, confidence intervals and interpretation limits.\n\n'+intro+'\n\nReproduce with `scripts/run_local.sh` (bounded local) or `scripts/submit_vista.slurm` (TACC). Large inputs are not part of this paper package.\n')
    print('Report completed',OUT/'summary.md',flush=True)
if __name__=='__main__':main()
