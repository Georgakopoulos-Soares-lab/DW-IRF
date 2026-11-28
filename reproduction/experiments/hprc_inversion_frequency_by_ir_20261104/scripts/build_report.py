"""Focused report: observed carrier frequency, not read-level VAF or recurrence."""
import sys
sys.dont_write_bytecode=True
import json,shutil
from datetime import datetime,timezone
import pandas as pd
from settings import *

def pct(value):return f'{100*value:.2f}%'
def pv(value):return 'NA' if pd.isna(value) else '<1e-300' if value==0 else f'{value:.4g}'
def table(headers,rows):return '\n'.join(['| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']+['| '+' | '.join(map(str,row))+' |' for row in rows])

def main():
    summary=pd.read_csv(EXP/'results/category_summary.tsv',sep='\t').set_index('ir_category');sensitivity=pd.read_csv(EXP/'results/clustering_sensitivity.tsv',sep='\t').set_index('analysis')
    tests=pd.read_csv(EXP/'results/statistical_tests.tsv',sep='\t');models=pd.read_csv(EXP/'results/size_adjusted_models.tsv',sep='\t');a=pd.read_csv(EXP/'results/inversion_alleles.tsv',sep='\t');v=json.loads((EXP/'metadata/analysis_validation.json').read_text());inputs=json.loads((EXP/'metadata/input_validation.json').read_text())
    primary_tests=tests[tests.analysis=='primary_100bp'];primary_models=models[models.analysis=='primary_100bp'].set_index('contrast');kw=primary_tests[primary_tests.test=='Kruskal-Wallis'].iloc[0];contrast=primary_models.loc['same_ir_paired_vs_ir_not_paired']
    rank_pair=primary_tests[(primary_tests.group_a=='ir_not_paired')&(primary_tests.group_b=='same_ir_paired')].iloc[0]
    category_table=table(['IR category','Alleles','Median carriers','Mean carriers','Median frequency','Mean frequency','Frequency Q1–Q3','Maximum frequency','Singletons'],[[LABELS[c],f'{int(r.n_inversion_alleles):,}',f'{r.median_carrier_count:g}',f'{r.mean_carrier_count:.3f}',pct(r.median_carrier_frequency),pct(r.mean_carrier_frequency),f'{pct(r.frequency_q25)}–{pct(r.frequency_q75)}',f'{pct(r.max_carrier_frequency)} ({int(r.max_carriers)} carriers)',pct(r.fraction_singleton)] for c in CATEGORIES for r in [summary.loc[c]]])
    thresholds=table(['IR category','≥2 carriers','≥5 carriers','≥10 carriers','≥20 carriers'],[[LABELS[c]]+[pct(summary.loc[c,f'fraction_ge_{k}_carriers']) for k in [2,5,10,20]] for c in CATEGORIES])
    pairwise=table(['Comparison (B versus A)','Cliff δ, B−A','Mean frequency difference, pp','Mean carrier ratio, B/A','Two-sided P','Holm P'],[[f'{LABELS[r.group_b]} versus {LABELS[r.group_a]}',f'{r.effect_size:.4f}',f'{100*r.mean_frequency_difference:.4f}',f'{r.mean_carrier_ratio:.3f}',pv(r.p_value),pv(r.p_holm)] for r in primary_tests.itertuples() if r.test.startswith('Mann')])
    size_table=table(['Contrast','Adjusted odds ratio [95% CI]','P','Holm P'],[[r.contrast,f'{r.odds_ratio:.3f} [{r.ci95_low:.3f}, {r.ci95_high:.3f}]',pv(r.p_value),pv(r.p_holm)] for r in models[models.analysis=='primary_100bp'].itertuples()])
    rows=[]
    for run in ['exact','tight_25bp','primary_100bp','loose_500bp']:
        r=sensitivity.loc[run];m=models[(models.analysis==run)&(models.contrast=='same_ir_paired_vs_ir_not_paired')].iloc[0]
        rows.append([run,f'{int(r.n_alleles):,}',f'{r.no_ir_mean_carriers:.3f}',f'{r.ir_not_paired_mean_carriers:.3f}',f'{r.same_ir_paired_mean_carriers:.3f}',pv(r.overall_kruskal_p),f'{m.odds_ratio:.3f} [{m.ci95_low:.3f}, {m.ci95_high:.3f}]',pv(m.p_holm)])
    cluster_table=table(['Geometry rule','Alleles','Mean carriers: no IR','Mean: other IR','Mean: paired IR','Overall P','Paired vs other IR: size-adjusted OR [95% CI]','Holm P'],rows)
    rows=[]
    for run in ['primary_representative_category','primary_concordant_only','both_confident_100bp']:
        r=sensitivity.loc[run];m=models[(models.analysis==run)&(models.contrast=='same_ir_paired_vs_ir_not_paired')].iloc[0]
        rows.append([run,f'{int(r.n_alleles):,}',f'{r.no_ir_mean_carriers:.3f}',f'{r.ir_not_paired_mean_carriers:.3f}',f'{r.same_ir_paired_mean_carriers:.3f}',f'{m.odds_ratio:.3f} [{m.ci95_low:.3f}, {m.ci95_high:.3f}]',pv(m.p_holm)])
    audit_table=table(['Sensitivity','Alleles','Mean carriers: no IR','Mean: other IR','Mean: paired IR','Paired vs other IR: size-adjusted OR [95% CI]','Holm P'],rows)
    aux=pd.read_csv(EXP/'results/category2_auxiliary_summary.tsv',sep='\t')
    aux_table=table(['Category-2 subtype','Alleles','Median carriers','Mean carriers','Singletons'],[[r.category2_subtype,f'{r.n_inversion_alleles:,}',f'{r.median_carriers:g}',f'{r.mean_carriers:.3f}',pct(r.fraction_singleton)] for r in aux.itertuples()])
    top=a[a.ir_category=='no_ir'].nlargest(5,'n_carriers');top_share=top.n_carriers.sum()/a.loc[a.ir_category=='no_ir','n_carriers'].sum()
    conclusion='The data do not support a general monotonic increase in inversion carrier frequency from no IR association to other IR association to same-IR paired arms. The no-IR group has the highest mean frequency under every tested geometry rule, and at the primary threshold all three groups have the same median and IQR. A smaller, specific paired-versus-other-IR association persists across the reasonable geometry thresholds and length-adjusted models, but is not statistically clear in the both-confident sensitivity.'
    report=f'''# HPRC inversion carrier frequency by DW-IRF arm relationship

**Conclusion:** {conclusion}

## Scope and source cohort

All scripts, intermediate files, results, figures, caches, logs and reports are inside `experiments/hprc_inversion_frequency_by_ir_20261104/`. Inputs were read from the completed broad 2026-10-10 analysis and the earlier 2026-09-12 analysis. No IRF, IR enrichment or null analysis was rerun; no new data were downloaded and no TACC access was needed. Existing outputs and `figures/data/` were not modified; the final audit is `metadata/protected_files_validation.json`.

The actual files contain **14,928 unique individual-level PASS autosomal PAV inversion records from 231 individuals**, CHM13v2/hs1, non-reference genotype and span ≥50 bp. HG002 is excluded as in the source cohort. Source confidence strata are 4,738 both-confident, 3,959 one-confident and 6,231 neither-confident records. Both-confident status is an annotation, not a primary exclusion.

Existing overlaps reproduce **12,772 any-arm records, 11,734 both-arm records and 7,951 same-IR paired-arm records**. There are 11,068 actual paired-IR mappings. Closed cut-coordinate arm intervals reproduce the source convention, including both boundaries. All paired mappings were independently checked against their actual left/right arm coordinates. The broad both-confident records and mappings reproduce the earlier subset.

## Approximate inversion allele units

The repository has a cross-individual **exact breakpoint representation** table, which was reused and reproduced as the diagnostic. No defensible broader inversion geometry clustering was found. Existing overlap groups cluster IR calls, so they were not used to define inversion alleles.

Distinct `(chromosome, left cut, right cut)` nodes are sorted geometrically. A node joins an existing cluster only if:

1. The chromosome matches.
2. The maximum minus minimum left cut is ≤ the chosen tolerance, and the same is true for right cuts.
3. The shortest inversion span is ≥90% of the longest span.
4. The common interval from the largest left cut to the smallest right cut covers ≥90% of the longest span.

Among eligible clusters, choose the closest original seed by maximum endpoint distance, then total endpoint distance, then seed coordinates. All earlier members must remain within these cluster-wide limits. This is **not single linkage**; an explicit chaining counterexample passed validation. Neither IR status, sample frequency nor IR identity enters clustering. The representative cuts are an actual member nearest the unweighted medians of the distinct endpoint pairs, with coordinate-only tie breaking.

Primary tolerance is **100 bp**, with **25 bp** tighter and **500 bp** looser sensitivities. The observed nearest compatible distinct-geometry diagnostic has median **16 bp** and Q3 **416 bp**, motivating this range. Compatible neighbors are found among 29 nearest nonidentical candidates and must have ≥90% reciprocal span overlap; they are not validated biological allele matches. This diagnostic cannot establish a true clustering tolerance. The common-span condition prevents short neighboring inversions from merging solely because they fit the absolute tolerance.

The primary clustering yields **4,001 approximate alleles** from all 14,928 records. There are **14,915 distinct allele–individual memberships**: 13 repeated within-person records are counted once. Every record belongs to exactly one allele at every threshold. The exact-pair diagnostic has 8,146 units; counts and carriers match the pre-existing broad table exactly.

For primary clusters, record membership is identical under the 25-bp run for {pct(a.tight_25bp_identical_record_membership.mean())}, and under the 500-bp run for {pct(a.loose_500bp_identical_record_membership.mean())}. Allele identity is approximate and individual clusters are not universally stable, even when aggregate ordering is stable. Per-cluster overlap counts and best membership Jaccards are saved in `results/inversion_alleles.tsv`.

## Three exclusive IR categories

- **No IR-arm association:** all member records have neither breakpoint in the retained arm union.
- **IR-associated, not same-IR paired:** at least one member record has arm association and no record has a valid opposite-arm mapping to the same retained IR call.
- **Same-IR paired arms:** at least one member record has a valid existing mapping to opposite arms of an actual retained IR call. This category takes precedence over other overlaps. Left/right evidence from different records is never combined to manufacture a pair.

This highest-evidence member rule is explicit because small coordinate jitter can cross an arm boundary. Only **9/4,001 clusters (0.225%)** mix record categories, all assigned paired precedence. Their paired-carrier support fractions are retained in `results/mixed_category_clusters.tsv`. These clusters account for the promotion of 184 originally nonpaired records into alleles with some paired evidence. Analyses using the IR-blind representative's existing category and using only category-concordant clusters check that this opportunity effect does not solely drive the contrast.

Category 2 is subdivided only in the auxiliary table, not in the main figure:

{aux_table}

## Carrier-frequency distributions

For each approximate allele, **carrier frequency = distinct supporting individuals / 231**. A person counts at most once per allele. These are observed cohort carrier frequencies, **not VAF**, not read fractions and not mutation-origin counts.

{category_table}

Every category has **median one carrier (0.433%) and Q1–Q3 of one–two carriers (0.433–0.866%)**; the corresponding frequency IQR width is 0.433 percentage points. The mean differs because of the distribution tails. The top five no-IR alleles account for **{pct(top_share)}** of no-IR allele–individual memberships; four have no both-confident carrier records. They are all FLAG-only calls. These are descriptive ascertainment flags, not proof that the calls are false. A common reference-orientation difference or a shared ancient allele could also produce many carriers.

{thresholds}

![Carrier frequency distributions](plots/inversion_carrier_frequency_by_ir_category.png)

The first panel shows the full carrier-frequency range, and the second resolves rare inversions with log-scaled integer carrier counts. Every primary allele is plotted with horizontal jitter only; values are not vertically perturbed. Box whiskers are 1.5×IQR, **not confidence intervals**. Violin smoothing is descriptive and bounded to observed support. The primary figure has exactly three IR categories.

## Rank-based comparisons and effect sizes

The tie-corrected Kruskal–Wallis statistic is **H={kw.statistic:.4f}, P={pv(kw.p_value)}**, with **rank eta-squared H={kw.effect_size:.5f}** (small effect). Tests use approximate inversion alleles as observations, not individual records or 231 people per allele.

{pairwise}

The two no-IR comparisons are not significant after Holm correction. Same-IR paired versus other IR-associated alleles has a small rank shift: **Cliff δ={rank_pair.effect_size:.4f}, Holm P={pv(rank_pair.p_holm)}**. The mean carrier-frequency difference is **{100*rank_pair.mean_frequency_difference:.4f} percentage points**, or {summary.loc['same_ir_paired','mean_carrier_count']-summary.loc['ir_not_paired','mean_carrier_count']:.3f} carriers per allele. This is not an increase in the median.

## Inversion-length sensitivity

Median representative lengths are **4,121 bp (no IR), 275,922.5 bp (other IR), and 250,804 bp (same-IR paired)**. This substantial size imbalance makes the unadjusted mean ordering insufficient to infer an IR effect.

The sensitivity model is:

`logit E[n_carriers / 231 | observed allele] = intercept + IR-category indicators + beta × log10(inversion length)`

It uses bounded binomial success/failure responses `[n_carriers, 231−n_carriers]` with **HC0 sandwich covariance at the allele level**. This is a quasi-mean association model; it does not assume the carrier counts follow an independent-binomial variance law. Pearson dispersion is **{contrast.pearson_dispersion:.2f}**, so naive binomial standard errors would be inappropriate. The sandwich covariance was independently reconstructed from one score vector per allele and matched the implementation. Category contrasts receive a separate Holm correction across the three model comparisons. The log-length coefficient describes a tenfold size change.

{size_table}

Same-IR paired versus other IR association retains an adjusted odds ratio of **{contrast.odds_ratio:.3f} [95% CI {contrast.ci95_low:.3f}–{contrast.ci95_high:.3f}], Holm P={pv(contrast.p_holm)}**. Neither category differs clearly from no-IR after size adjustment. Odds ratios refer to the modeled mean observed carrier fraction, not an inversion mutation rate. Standardized predictions over the pooled length distribution are saved in `results/size_standardized_predictions.tsv`; size-bin descriptive results are in `results/size_stratified_frequency.tsv`.

## Clustering and annotation sensitivity

{cluster_table}

Across **25/100/500 bp**, mean ordering remains **other IR < same-IR paired < no IR**. All medians remain one carrier. Thus there is no robust three-step increasing gradient. The more specific same-IR paired versus other-IR mean contrast and its length-adjusted direction persist across these clustering choices. Exact pairs are a jitter diagnostic: the adjusted paired-versus-other contrast is weaker and not significant when coordinate fragmentation is left unresolved.

{audit_table}

The representative-category and concordant-only sensitivities retain the narrower paired-versus-other contrast. The both-confident subset contains **4,738 records collapsing into 886 approximate alleles** (48 no-IR, 410 other IR, 428 paired IR). Its paired-versus-other adjusted contrast is not statistically clear. This sensitivity removes known nonconfident carrier observations and uses the fixed 231-person denominator; it measures detected support under stricter confidence filtering, not callable allele frequency. It therefore warrants caution rather than serving as a definitive validation of the broader result.

![Clustering sensitivity](plots/clustering_sensitivity.png)

## Dosage and interpretation limits

The source table contains 13,243 fully called carrier genotypes and **1,685 partially missing genotypes** (`1|.` or `.|1`). It lacks harmonized per-allele genotypes/callability for noncarriers. Consequently, reliable alternate allele frequency cannot be calculated from these compact tables, and it was not substituted for carrier frequency. No large VCF retrieval was necessary for the primary task.

This is a cohort-ascertained analysis of observed approximate inversion alleles. Important limits are:

- Nearby structurally distinct alleles may merge, and more divergent breakpoint representations may remain split. Geometry is not sequence-resolved allele identity.
- Observed allele frequencies depend on assembly/mapping accuracy, call source, local confidence and cohort composition. The fixed denominator 231 is not an allele-specific callability denominator.
- Highest-evidence category assignment can favor clusters with more observations; mixed-category and representative-category audits mitigate this concern without eliminating all ascertainment effects.
- Alleles may remain dependent through genomic proximity, shared carriers and population structure. Rank-test and sandwich-model uncertainty is exploratory and does not account for all such dependence.
- The size model uses a linear log10-length term and observed alleles only; zero-carrier alleles are absent. It is not a mechanistic selection, mutation-rate, demography or age model.
- Many carriers may share a single ancestral allele. **Carrier frequency is not evidence for independent recurrent inversion origins.**

## Files, provenance and validation

- `results/inversion_alleles.tsv`: primary geometry, carriers, category, supporting IR calls, membership and stability audit.
- `results/category_summary.tsv`: complete primary distributions, quartiles and carrier thresholds.
- `results/statistical_tests.tsv`: rank tests, Holm correction, effect sizes and robust joint model tests for every sensitivity.
- `results/size_adjusted_models.tsv`, `size_standardized_predictions.tsv`, `size_stratified_frequency.tsv`.
- `results/clustering_sensitivity.tsv`, `category_summary_all_sensitivities.tsv`.
- `results/record_to_allele_assignments.tsv.gz`: every input record's cluster under every geometry rule.
- `results/mixed_category_clusters.tsv`, `common_alleles_audit.tsv`, `category2_auxiliary_summary.tsv`.
- `plots/inversion_carrier_frequency_by_ir_category.{{pdf,png}}`, `plots/clustering_sensitivity.{{pdf,png}}`; each has a `.source.tsv`.
- `metadata/source_manifest.tsv`: read-only input paths, sizes and SHA256 hashes; no downloads.
- `metadata/input_validation.json`, `clustering_parameters.json`, `statistical_methods.json`, `model_fits.json`, `analysis_validation.json` and `protected_files_validation.json`.

Input counts, every-record assignment, person deduplication, exclusive categories, exact-pair replication, IR boundary definitions, anti-chaining behavior, fixed denominator and model covariance all passed validation. The protection audit covers all existing project files by size/mtime and 1,587 protected input/paper-data files by SHA256. See its JSON for the final result.

Method references: [Rank eta-squared H](https://easystats.github.io/effectsize/reference/rank_epsilon_squared.html), [SciPy Kruskal–Wallis](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.kruskal.html), [SciPy tie-corrected Mann–Whitney U](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.mannwhitneyu.html), [statsmodels grouped-binomial GLM](https://www.statsmodels.org/stable/generated/statsmodels.genmod.generalized_linear_model.GLM.html).
'''
    (EXP/'REPORT.md').write_text(report)
    readme='''# HPRC inversion carrier frequency by IR relationship

This local experiment reuses the completed CHM13v2/hs1 HPRC PAV inversion and DW-IRF overlap tables. It does not rerun IRF or the earlier enrichment analysis. All new artifacts remain in this directory; `figures/data/` and all previous experiment outputs are protected read-only inputs.

See [REPORT.md](REPORT.md) for counts, statistics, effect sizes, clustering sensitivity and limitations. Carrier frequency means distinct individuals / 231; it is not read-level VAF or evidence of independent mutation origins.

## Reproduction

From the repository root, run:

```bash
bash experiments/hprc_inversion_frequency_by_ir_20261104/scripts/run.sh
```

The script reuses `tools/repeat_finder_analysis_env/bin/python` with installed numpy, pandas, scipy, statsmodels and matplotlib. No dependency installation, network download or TACC access is needed. Bytecode is disabled and Matplotlib/XDG caches are directed inside this experiment. Existing results are read only.

The pipeline captures a protected-file baseline once, checks the input cohort and saved IR definitions, builds geometry-only bounded-diameter clusters, calculates carrier summaries/rank tests/robust size-adjusted models, renders PNG/PDF figures, checks all analysis invariants and verifies the protected files. Do not reset the baseline to hide external changes.

Primary geometry tolerance: 100 bp; sensitivities: 25 bp and 500 bp; exact cut pairs: diagnostic. All clustered runs require ≥90% span similarity and a shared interval covering ≥90% of the longest member, with no single-linkage chaining. Categories use strongest existing within-record IR evidence, with representative/concordant-only audits. The old both-confident subset is independently reclustered as a secondary sensitivity.

Main outputs are `results/inversion_alleles.tsv`, `category_summary.tsv`, `statistical_tests.tsv`, `clustering_sensitivity.tsv` and `plots/inversion_carrier_frequency_by_ir_category.{pdf,png}`. Plot-source TSVs and complete record membership tables are included. All source paths/hashes are listed in `metadata/source_manifest.tsv`.
'''
    (EXP/'README.md').write_text(readme)
    execution=dict(completed_utc=datetime.now(timezone.utc).isoformat(),environment='local',TACC_access=False,new_data_download_bytes=0,primary_records=14928,individuals=231,primary_alleles=4001,primary_category_counts=v['primary_category_counts'],primary_overall_p=float(kw.p_value),overall_eta_squared_H=float(kw.effect_size),paired_vs_other_ir_cliffs_delta=float(rank_pair.effect_size),paired_vs_other_ir_rank_holm_p=float(rank_pair.p_holm),paired_vs_other_ir_size_adjusted_OR=float(contrast.odds_ratio),paired_vs_other_ir_size_adjusted_CI95=[float(contrast.ci95_low),float(contrast.ci95_high)],paired_vs_other_ir_size_adjusted_holm_p=float(contrast.p_holm),general_monotonic_frequency_increase_supported=False,interpretation=conclusion,figures_visually_reviewed=True)
    (EXP/'metadata/execution.json').write_text(json.dumps(execution,indent=2)+'\n')
    (EXP/'metadata/discovery.json').write_text(json.dumps(dict(searched_roots=['experiments/','scripts/'],search_patterns=['inversion.*cluster','cluster.*inversion','carrier','allele','frequency','exact.breakpoint'],existing_inversion_clustering='exact breakpoint representations only',ineligible_prior_grouping='IR-call reciprocal-overlap connected components; would make allele unit depend on IR architecture',source_of_request='user pasted specification cc0593b8-6909-442b-ab0a-4de6feafd35b'),indent=2)+'\n')
    print(conclusion,flush=True)

if __name__=='__main__':main()
