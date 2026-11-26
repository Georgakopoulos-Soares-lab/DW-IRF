"""Write the statistical audit from independently reconstructed numerical tables."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from common import EXP, LABELS


def read(name):
    return pd.read_csv(EXP/f'results/{name}.tsv', sep='\t')


def markdown(frame):
    def fmt(value):
        if pd.isna(value):
            return 'NA'
        if isinstance(value, (int, np.integer)):
            return f'{value:,}'
        if isinstance(value, (float, np.floating)):
            return f'{value:,.0f}' if value.is_integer() else f'{value:,.3f}'
        return str(value).replace('|', ' / ')
    lines = ['| '+' | '.join(frame.columns)+' |', '| '+' | '.join(['---']*len(frame.columns))+' |']
    lines += ['| '+' | '.join(fmt(value) for value in row)+' |' for row in frame.itertuples(index=False, name=None)]
    return '\n'.join(lines)


def main():
    design = read('l1_sampling_design')
    units = read('l1_weight_reconstruction')
    contributions = read('l1_stratum_contributions')
    diagnostics = read('l1_weight_diagnostics')
    estimates = read('l1_recomputed_estimates')
    influence = read('l1_influence_sensitivity')
    overview = estimates[estimates.comparison.ne('Recent minus older')][[
        'comparison','sample_n','raw_positive','raw_fraction','weighted_fraction','kish_ESS','ci_low','ci_high'
    ]].copy()
    for column in ['raw_fraction','weighted_fraction','ci_low','ci_high']:
        overview[column] *= 100
    overview.columns = ['Group','Raw n','Raw positive','Raw %','Weighted %','Kish ESS','95% lower %','95% upper %']
    diag_display = diagnostics[[
        'age_group','population_N','sum_weights','weight_min','weight_median','weight_max',
        'weight_cv_population','ESS_fraction_of_sample','chromosome_n','shared_arm80_clusters',
        'shared_arm80_cluster_weight_Kish','top5_denominator_fraction','top10_denominator_fraction',
        'top5_positive_numerator_fraction','top10_positive_numerator_fraction'
    ]].copy()
    table = contributions[[
        'age_group','stratum','population_N','sample_n','positive_n','raw_fraction','weight',
        'population_share','weighted_estimate_contribution','weighted_minus_raw_contribution'
    ]].copy()
    table = table.sort_values(['age_group','stratum'])
    for column in ['raw_fraction','population_share','weighted_estimate_contribution','weighted_minus_raw_contribution']:
        table[column] *= 100
    table.columns = ['Group','Stratum','Population N','Sample n','Positive n','Raw %','Weight',
                     'Population %','Weighted contribution, pp','Weighted−raw contribution, pp']
    aggregate = contributions.groupby(['age_group','stratum_proxy'], as_index=False).agg(
        population_N=('population_N','sum'),sample_n=('sample_n','sum'),
        positive_n=('positive_n','sum'),weighted_contribution=('weighted_estimate_contribution','sum')
    )
    aggregate['population_percent'] = aggregate.population_N / aggregate.groupby('age_group').population_N.transform('sum')*100
    aggregate['weighted_contribution_pp'] = aggregate.pop('weighted_contribution')*100
    bounds = estimates[['comparison','unresolved_n','unresolved_weight_share','unresolved_all_negative_estimate',
                        'unresolved_all_positive_estimate','resolved_only_conditional_estimate']].dropna(subset=['unresolved_n']).copy()
    for column in bounds.columns[2:]:
        bounds[column] *= 100
    sensitivity_names = [
        'delete_one_observation_recalibrated','delete_one_stratum',
        'delete_one_shared_arm_cluster_recalibrated','weight_cap_p90','weight_cap_p95','weight_cap_p99',
        'L1_aligned_fraction_ge0.25','L1_aligned_fraction_ge0.5','L1_aligned_fraction_ge0.75',
        'equal_observed_cluster_paired80','equal_observed_cluster_shared_arm80','min_stratum_n_10',
        'resolved_only','unresolved_all_positive'
    ]
    sensitivity = influence[influence.sensitivity.isin(sensitivity_names)].groupby(
        ['age_group','sensitivity'],as_index=False
    ).agg(minimum=('estimate','min'),maximum=('estimate','max'))
    sensitivity[['minimum','maximum']] *= 100
    previous = EXP/'reports/pre_sampling_audit_20261123'
    mixed_age_counts = units.groupby('age_group').both_age_label_sets.sum()
    text = f'''# L1 sampling-weight and uncertainty audit

Completed locally on 23 November 2026. The audit reads the existing paired-coordinate frame and sequence scores. It reconstructs selection and inference without sequence alignment, repeat discovery, new datasets or remote compute. Original reports, summary table, Figure F and plotting/summary code are preserved in `reports/pre_sampling_audit_20261123/`, with hashes in its manifest.

## Executive findings and exact reportable estimates

**The population weights are correct for the recorded representative-pair sampling frame. The former confidence intervals do not estimate uncertainty under that sampling design.** The older-group point estimate is highly concentrated in a few large strata. Its raw-to-weighted increase is justified by their actual record counts, while its precision and biological interpretation require qualification.

{markdown(overview)}

The recent-minus-older difference in the **pipeline-validated fraction** is **13.2927 percentage points**, with a conservative 95% design bound of **−17.8767 to 44.4621 points**. These bounds are conditional on treating the pseudorandom hash ordering as uniform sampling within strata. They support no resolved positive age-group difference. Kish ESS quantifies weight concentration for these records; it is not a count of independent evolutionary events.

The original weighted point estimates reproduce to numerical precision. The material numerical correction is the uncertainty interval. Old recent/older geographic intervals were 79.07–100.00% and 70.78–89.69%. The corrected design bounds are **73.99–100.00%** and **54.76–100.00%**. The changed label is equally important: these are validated pipeline outcomes in a specified catalogue-record frame, with unresolved outcomes retained.

## 1. Reconstructed frame, target and selection

The source contains 12,153,448 saved locus80 representatives of 12,883,974 retained DW-IRF calls. The L1 frame is restricted to representatives with any arm overlap with at least one of the 15 previously studied exact L1 labels. It is not a genome-wide sample of all physical L1 insertions, all L1 subfamilies, or independent rearrangement neighborhoods.

A representative can associate with several labels. The original code assigns one primary focal label by descending minimum left/right focal occupancy, then total focal-overlap bp, then lexicographic label. This creates **10,679,389 unique representative-pair IDs**, partitioned into **8,415,272 recent-assigned** and **2,264,117 older-assigned** records. The age label belongs to that assigned annotation, and does not date the IR.

Each label has three pre-validation strata. `both_arms_majority` requires opposite-copy annotations and focal occupancy ≥50% in both arms. `both_arms_mixed` requires opposite copies and occupancy ≥10% in both arms, while failing the majority rule. `limited_or_one_sided` is the remainder. The focal label can be scarce or absent in one arm while the other arm contains a different L1 subfamily. Family-level CIGAR attribution can therefore be positive in the last stratum.

There are **45 nonempty strata**, each sampled at **n=8 without replacement**, for 360 records. Population stratum sizes range from **10 to 1,869,860**. Recent groups have six labels × three strata × eight records = 144. Older groups have nine labels × three strata × eight records = 216. Every stratum is represented; none was omitted, excluded or replaced after scoring. All 360 sampled IDs occur exactly once in the sequence table, including 97 unresolved results.

The sampler orders each stratum by `hash(ir_id || subfamily || '20261123')` using DuckDB 1.4.2, and takes the first eight. The realized set was independently reconstructed from the existing complete pair table, recomputing primary labels, occupancy classes, chromosome counts and the global lowest hashes. Every selected ID and assigned stratum matches. Each chromosome's lowest eight candidates suffice to recover a global lowest-eight set, so this check runs with a 1-GB query limit.

This is reproducible pseudorandom hash selection. Nominal inclusion probability is `pi_s = min(8,N_s)/N_s` under the usual uniform-hash-order assumption. A fixed hash ordering is not itself a mathematical certificate of random permutation or inter-stratum independence. The audit verifies exact reproduction and denominators; it does not claim to prove that assumption from one realized draw. All design-based coverage statements below are conditional on it. The reproducibility salt/seed is **20261123**; inference itself is deterministic.

The sample unit is a **catalogued representative pair**, with two arms. Neither its 80% geometry collapse nor its identifier guarantees an independent physical neighborhood. No cluster-size expansion enters the population weights. Consequently the target is representative-pair frequency, not raw-call frequency or unique-genomic-base coverage.

The recent/older estimators use the same rules, but exclusive focal assignment does not make a pair biologically age-exclusive. Any-overlap annotations from both studied age-label sets occur at **{int(mixed_age_counts['Recent HS/PA2–6'])} recent-assigned** and **{int(mixed_age_counts['Older PA7–16'])} older-assigned** sampled pairs. Annotation co-occurrence does not establish correspondence of those labels in the alignment. The assigned group cannot date both arms or the IR itself.

## 2. Weight reconstruction and estimator

For stratum s, every sampled record has weight `w_s = N_s/n_s`. Saved files store `n_s/N_s`, and the original analysis computes its reciprocal. The audit independently recomputes the integer N and realized n for all strata. No denominator or sampling-probability error was found. Tiny reciprocal differences, at most approximately 2.2e−9 in absolute weight, arise from floating-point TSV parsing; relative discrepancies are below 4.4e−13 and do not change reported estimates.

The Hájek estimator is `sum(w_i*y_i)/sum(w_i)`. Here `sum(w_i)=sum(N_s)` exactly, because n_s is fixed and all strata are observed. It therefore also equals the Horvitz–Thompson expanded positive total divided by known group N, or `sum((N_s/N)*mean(y_s))`. Under the nominal design it is unbiased for the fixed-frame pipeline-positive fraction.

The indicator is one only for an adequate inverted alignment with at least half of its paired alignment columns annotated as L1 on both sides. It uses **any-L1** attribution, while the focal-label attribution is separately saved. Failed or inadequate alignments remain unresolved. Their indicator is zero for the endpoint “validated L1-dominated,” and their biological substrate class remains unknown. Removing them would change the estimand.

`l1_weight_reconstruction.tsv` contains all 360 IDs, original and reconstructed probabilities/weights, group and stratum, N and n, positive indicator, alignment status, both arm coordinates/lengths, spacer, identity, focal fractions, family-level alignment fraction, cluster size and overlap-cluster identifiers.

## 3. Weight concentration and effective sample size

{markdown(diag_display)}

Recent Kish ESS is **51.7863**, or **35.96%** of n=144. Older Kish ESS is **29.9729**, or **13.88%** of n=216. The weight coefficient of variation, using population SD over sampled records, is **1.3344 recent** and **2.4913 older**. Weight percentiles and both sample/population SD conventions are exported in `l1_weight_diagnostics.tsv`.

Older weights range from **1.25** to **131,144.875**, with median **389.375**. Its five largest-weight observations account for **28.96% of the denominator** and **36.40% of the positive numerator**. The top ten account for **49.63%** and **62.38%**, respectively. Ties are ordered by ID for reproducible summaries.

All 360 paired-coordinate geometries are distinct. No two sampled pairs match both arms at 50% or 80% reciprocal overlap. A stricter dependence graph joining pairs that share any arm at ≥80% reciprocal overlap has **339 components** and **23 edges**, with no cross-age edges. These represent **133 recent** and **206 older** observed components. The recent sample covers **21 chromosomes** and the older sample covers **24**. All frame chromosomes were included in the population reconstruction, even when the sample misses a chromosome in one age group.

Summing weights within shared-arm components gives diagnostic Kish values **51.7863 recent** and **29.9657 older**. Thus observed shared arms scarcely change the weight-concentration diagnosis. These component counts and diagnostics are not design weights for the population of genomic neighborhoods; that population and its component inclusion probabilities were not sampled or enumerated.

## 4. Why older 40.3% becomes 79.6%

The raw older percentage gives equal weight to every sampled record, effectively equalizing its 27 strata. The weighted percentage restores their very unequal populations. The **L1PA7 limited/one-sided stratum** contains **1,049,159 records**, or **46.34%** of the older frame, and all eight sampled records are positive. It alone contributes **46.34 percentage points** to the weighted older estimate. The **L1PA8 limited/one-sided stratum** contains **298,418 records**, or **13.18%**, also with eight positives of eight. Together, these **16 observations represent 59.52% of the older denominator** and about **74.80% of its weighted positive total**.

L1PA7 limited/one-sided adds **42.63 points** to the weighted-minus-raw discrepancy, L1PA8 limited/one-sided adds **9.48 points**, and L1PA7 majority adds **7.51 points**. Downweighting the other sampled strata offsets part of those increases, leaving the net **39.2902-point** increase. These are actual population frequencies under the original focal-assignment rule, rather than a redefined favorable target.

{markdown(aggregate)}

The rare mixed-focal stratum collectively makes up only **0.0474%** of the older frame but one-third of its sample. In this particular draw, however, all three older proxy classes happen to have **29/72 raw positives**. Therefore downweighting the rare proxy class alone cannot explain the increase: unequal **subfamily frequencies within each class**, especially L1PA7 and L1PA8, are decisive.

The equal-eight design is useful for inspecting rare subfamilies and architecture classes. It is inefficient for precise population averages when one stratum represents almost half the older frame. A large raw/weighted discrepancy here is not a weighting error, but the resulting precision cannot be inferred from n=216 alone.

## 5. Confidence-interval audit and replacement

The former implementation resampled chromosomes from the observed sample while retaining fixed individual weights, then recomputed the weighted ratio. It did not keep stratum sample counts or population totals calibrated in each replicate. Some strata could disappear and others expand. It cannot generate an unobserved failure in an influential 8/8-success stratum. It also leaves the unrepresented eligible records outside a chromosome's observed sample without a design-based resampling mechanism. Those intervals describe conditional geographic variation, not validated 95% uncertainty for the fixed stratified frame.

The corrected primary interval uses a conservative bounded-outcome concentration bound for independent SRS without replacement within strata. For `W_s=N_s/N`, define `V=sum(W_s^2/n_s)` over noncensus strata. Then `P(abs(theta_hat-theta)>=t) <= 2*exp(-2*t^2/V)`. The 95% radius is `sqrt(V*log(40)/2)`, clipped to [0,1] for a fraction. The contrast uses `V_recent+V_older` and is clipped to [−1,1]. This retains uncertainty even for all-success or all-failure cells.

The without-replacement validity follows from the convex moment-generating-function comparison with with-replacement sampling, followed by the bounded-variable bound. The stratified extension multiplies the independent stratum bounds. Biological outcomes may be correlated or overlapping because they are fixed attributes of the finite record population; the required independence concerns the randomized selections across strata. This does not yield inference for a superpopulation of independent genomic neighborhoods. [Bardenet and Maillard, 2015, Lemmas 1.1 and 1.3 and Proposition 1.2](https://arxiv.org/pdf/1309.4029)

A second conservative check exactly inverts the hypergeometric distribution for each stratum's unknown positive count, allocates 0.05/45 error per stratum and combines population-weighted bounds. It explicitly handles finite populations and small strata, with joint coverage across groups under the nominal design. Those simultaneous bounds are broader: **32.69–99.90% recent**, **27.30–95.96% older**, and **−63.28 to 72.60 points** for their difference. They are sensitivity checks rather than a sharper main interval.

The usual plug-in design variance is also exported, using the finite-population correction `1−n_s/N_s` and within-stratum sample variance. Its SE is **3.92 points recent** and **2.92 points older**. Normal intervals from it rely on approximations that are questionable here because dominant strata contain eight observations and several have no observed failures. They are marked diagnostics and are not the reported primary CIs.

No individual-IR bootstrap is used in the correction. The exact and concentration calculations need no Monte Carlo seed beyond the saved selection salt. Kish ESS is a requested concentration diagnostic; there is no single identified “true biological ESS” without a defined neighborhood population and corresponding design.

## 6. Unresolved outcomes and influence sensitivities

{markdown(bounds)}

Unresolved outcomes are **9/144 recent** and **88/216 older**, representing **7.13%** and **20.42%** of their respective weighted denominators. Among resolved records alone the weighted L1-dominated fraction is **99.994% recent** and **99.986% older**. That restricted comparison is strongly selected on resolution and cannot replace the original target.

If every unresolved outcome were truly L1-dominated, the weighted fractions would be **99.995%** and **99.989%**, nearly eliminating the contrast. Allowing the two groups' unknown outcomes to vary separately gives an estimated missing-outcome range of **−7.1279 to 20.4266 points** for latent dominance before sampling uncertainty, conditional on resolved classifications being correct. The observed weighted age gap therefore mostly tracks resolution success. Failed alignment cannot be used as evidence that older IRs lack L1-derived homology.

{markdown(sensitivity)}

Deleting one observation and recalibrating its remaining stratum to the same population N gives older estimates **78.53–81.10%**, and recent estimates **92.10–95.13%**. Deleting one shared-arm component with stratum recalibration gives the same extrema. Single-observation influence is appreciable but does not by itself account for the large raw/weighted discrepancy.

Leave-one-out stability cannot create unseen failures. An influential 8/8-positive cell remains all positive after dropping any one member. That local stability does not establish precision of its population fraction; the corrected bounds retain uncertainty for such cells.

Dropping one whole older stratum gives **61.92–85.09%**, explicitly for different target populations. Capping older weights at the observed 90th/95th percentiles gives **68.59%/69.43%**; these capped estimators no longer target the original population without bias. The 99th-percentile cap leaves this draw unchanged. Recent capped estimates remain around **92.8–92.9%**. These findings show material dependence of the older estimate on population composition.

Requiring at least ten sampled records per stratum leaves **no eligible strata**. The minimum-eight rule retains all of them and adds no new robustness evidence. A data-based restriction to better-resolved or more favorable strata would select on the outcome and is not adopted.

Paired-coordinate deduplication at 80% or 50% changes none of the sampled counts. Equal-weight observed shared-arm-component means are **89.47% recent** and **41.02% older**, close to raw sample proportions. They describe the observed components and are not unbiased estimates for the unknown population of physical loci. An inverse-probability estimate for that alternative population cannot be recovered from these record weights alone.

Changing the aligned L1-attribution threshold from 50% to 25% or 75% barely changes the weighted points, although raw classifications can change in rare strata. The classification threshold is therefore less consequential here than weight concentration and unresolved alignments. Conventional point contrasts remain positive under weight caps and deletions, but the corrected uncertainty and unknown outcomes do not support a robust biological age contrast.

## 7. Earlier analyses, Figure F and claim audit

The earlier `te_subfamily_age_ir_20261115/scripts/pair_sample.py` uses a seeded reservoir of up to 32 representatives per subfamily, restricted to saved same-subfamily TE-dominated geometry and long spacers. Its 150/192 versus 84/288 results validate opposed L1 tracts in that selected frame. The older `pairs.py` and `pair_summary.py` also analyze separately sampled genomic copy-pair opportunities, including direct-orientation controls. Their weights concern opportunity counts. Those are different units and ascertainment schemes from the present full-arm, 45-stratum sample.

The new 360 scored IDs match the new sampling manifest exactly. The 480 earlier targeted results are exported separately as reused evidence; none was appended to this Figure F sample. Its blue L1-dominated category uses family-level paired alignment columns. Exact focal-subfamily alignment correspondence is a separate field and must not be substituted for the family-level endpoint.

The former Figure F displayed weighted percentages while emphasizing raw n=144/216 and chromosome-bootstrap intervals. Its generic “fraction of L1-associated pairs” label could be read as a biological substrate-prevalence claim across independent loci. The corrected figure identifies the **catalogued representative-pair frame**, shows raw counts, Kish ESS and population N, explicitly labels validated outcomes/unresolved cases, and draws the conservative design bounds. The original is preserved intact in the archive, and new source tables include all diagnostics and estimates.

**The original Figure F should not be used with its original CI labels.** The corrected version is suitable as a transparent descriptive validation figure, preferably supplementary. It should not serve as the main evidence for a recent-versus-older biological effect or an estimate across independent genomic neighborhoods. A main-text use would need the full conditional frame and unresolved caveats in its legend.

A supported narrower statement is:

> In a stratified sample of catalogued long IRs, direct sequence alignments supported L1-derived sequence on both sides of at least half the paired alignment columns at 216 of 360 representative pairs. This demonstrates substantial L1-derived homology at those validated loci. Estimates of catalogue-wide prevalence and its association with subfamily age remain limited by unequal sampling weights and unresolved alignments.

Coordinate overlap, alignment-core L1 dominance, a pair consisting primarily of L1 across its full arms, and an initiating L1 insertion are different claims. Here adequate alignments must cover ≥50% of both full arms; the L1 threshold applies to the paired alignment columns within that alignment. The evidence does not establish that L1 occupies most of every full arm or caused the IR to form.

## 8. Direct answers to the eight requested questions

1. **Weights correct?** Yes for the original representative-record frame, under the stated pseudorandom uniform-selection assumption. Every N, selected ID, stratum and nominal inclusion probability was reconstructed.
2. **Why 40.3% becomes about 80%?** Large L1PA7/L1PA8 strata have high observed validation rates and dominate the actual older frame. Equal sample allocation oversampled much rarer labels/classes. The population correction is quantitatively real.
3. **Effective sample sizes?** Kish **51.7863 recent** and **29.9729 older**. These are 35.96% and 13.88% of actual sample n; independent biological ESS is unidentified. Shared-arm component diagnostics do not materially change those values.
4. **Old CIs justified?** Not as design-based population CIs. Replaced with conservative nominal-design bounds and exact finite-population checks.
5. **Stable?** Stable to attribution cutoffs and one-record deletions; materially sensitive to older stratum composition, capping and unresolved outcomes. A precise approximately-80% biological prevalence is not established.
6. **Main Figure F?** Replace the original. The corrected figure is appropriate for descriptive validation, preferably supplementary, with the fixed frame and uncertainty explicit.
7. **Exact numbers?** Report 129/144 and 87/216 raw; weighted **92.8607% [73.9884–100%]** and **79.5680% [54.7613–100%]** for pipeline validation; difference **13.2927 points [−17.8767,44.4621]**. Label the bounds conservative and conditional on the nominal sampling model.
8. **Strongest biology?** Direct evidence establishes L1-derived homology at many sampled long-IR loci. The prevalence across independent loci, an age effect on true substrate dominance, and causal IR formation are not established by these weighted percentages.

## Reproduction, tests and files

The audit uses the existing experiment-local DuckDB 1.4.2, with one thread and a 1-GB query limit. New processing is local, with no new data or sequence alignment. All 11 regression tests pass, including exact hypergeometric coverage in a small enumerated population and nonzero uncertainty for eight-of-eight success cells. The original analytical scores are unchanged.

```bash
PY=python3
EXP=experiments/te_architecture_followup_20261123
PYTHONDONTWRITEBYTECODE=1 $PY "$EXP/scripts/audit_l1_sampling.py"
PYTHONDONTWRITEBYTECODE=1 $PY -m unittest discover -s "$EXP/tests" -v
MPLCONFIGDIR=/tmp/dwirf_evo_mpl PYTHONDONTWRITEBYTECODE=1 $PY "$EXP/scripts/plot_l1_validation.py"
PYTHONDONTWRITEBYTECODE=1 $PY "$EXP/scripts/write_l1_sampling_audit.py"
```

`--from-reconstruction` reuses the independently reconstructed chromosome counts and lowest-hash selection for deterministic rechecking of the calculations. It does not substitute saved sampling weights for frame reconstruction.

Required outputs are in `results/l1_sampling_design.tsv`, `l1_weight_reconstruction.tsv`, `l1_stratum_contributions.tsv`, `l1_weight_diagnostics.tsv`, `l1_recomputed_estimates.tsv` and `l1_influence_sensitivity.tsv`. Extra reconstruction and overlap tables retain evidence. Corrected Figure F is `figures/F_l1_sampled_sequence_substrates.pdf` with PNG and three source TSVs. Original Figure F and related report/table/code versions are in `reports/pre_sampling_audit_20261123/`.

## Appendix. Every stratum and its contribution

Weights are constant within a stratum. Weighted contributions sum to the group estimate. The final column decomposes the weighted-minus-raw difference and can be negative. Units “pp” are percentage points.

{markdown(table)}
'''
    (EXP/'reports/L1_SAMPLING_WEIGHT_AUDIT.md').write_text(text)


if __name__ == '__main__':
    main()
