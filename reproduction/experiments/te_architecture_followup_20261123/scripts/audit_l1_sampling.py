"""Reconstruct L1 validation sampling and audit finite-population inference.

This script reads existing coordinates and scores. It does not align sequence,
recompute repeat annotation, or run repeat discovery.
"""
from collections import defaultdict
from pathlib import Path
import hashlib
import json
import math
import shutil
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
from scipy.stats import hypergeom, norm

from common import EXP, OLD, LABELS, SIZES

import duckdb

ARCHIVE = EXP / 'reports/pre_sampling_audit_20261123'
SEED = 20261123
ALPHA = 0.05
RECENT = 'Recent HS/PA2–6'
OLDER = 'Older PA7–16'
PROXIES = ['both_arms_majority', 'both_arms_mixed', 'limited_or_one_sided']


def read_result(name):
    return pd.read_csv(EXP / f'results/{name}.tsv', sep='\t')


def save_result(frame, name):
    frame.to_csv(EXP / f'results/{name}.tsv', sep='\t', index=False, na_rep='NA')


def age_group(label):
    return RECENT if label in LABELS[:6] else OLDER


def preserve_originals():
    paths = [
        'REPORT.md', 'L1_ARM_ARCHITECTURE_REPORT.md', 'DATA_AUDIT.md', 'README.md',
        'reports/FIGURE_LEGENDS.md', 'results/l1_sequence_class_summary.tsv',
        'figures/F_l1_sampled_sequence_substrates.pdf',
        'figures/F_l1_sampled_sequence_substrates.png',
        'figures/F_l1_sampled_sequence_substrates.data.source.tsv',
        'scripts/summarize_validation.py', 'scripts/plot_figures.py',
        'scripts/write_reports.py', 'config/run_metadata.json',
        'config/output_manifest.json',
    ]
    records = []
    for relative in paths:
        target = ARCHIVE / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists() and not (EXP / relative).exists():
            continue
        if not target.exists():
            shutil.copy2(EXP / relative, target)
        records.append({
            'path': relative,
            'sha256': hashlib.sha256(target.read_bytes()).hexdigest(),
            'bytes': target.stat().st_size,
        })
    (ARCHIVE / 'manifest.json').write_text(json.dumps(records, indent=2) + '\n')


def reconstruct_frame():
    """Recover one primary focal assignment per original representative ID.

    Taking eight lowest hashes per chromosome and then the eight lowest globally
    is equivalent to a global eight-lowest selection. Full frame counts are
    independently recomputed from raw geometry and annotation-overlap fields.
    """
    connection = duckdb.connect()
    connection.execute("SET memory_limit='1GB'")
    connection.execute('SET threads=1')
    connection.execute('SET preserve_insertion_order=false')
    connection.execute(f"SET temp_directory='{EXP}/data/sampling_audit_spill'")
    source = EXP / 'results/l1_pair_occupancy.parquet'
    counts = []
    candidates = []
    for chrom in SIZES:
        connection.execute(f"""
            CREATE OR REPLACE TEMP TABLE primary_chr AS
            WITH geometry AS (
                SELECT ir_id, chrom, subfamily, left_start, left_end,
                       right_start, right_end, left_bp, right_bp,
                       opposite_copies, spacer, identity, cluster_size,
                       least(left_bp::DOUBLE / (left_end-left_start),
                             right_bp::DOUBLE / (right_end-right_start)) AS fraction
                FROM read_parquet('{source}') WHERE chrom=?
            ), labelled AS (
                SELECT *, CASE
                    WHEN opposite_copies=1 AND fraction>=0.5 THEN 'both_arms_majority'
                    WHEN opposite_copies=1 AND fraction>=0.1 THEN 'both_arms_mixed'
                    ELSE 'limited_or_one_sided'
                END AS stratum_proxy
                FROM geometry
            )
            SELECT * FROM labelled
            QUALIFY row_number() OVER (
                PARTITION BY ir_id
                ORDER BY fraction DESC, left_bp+right_bp DESC, subfamily
            )=1
        """, [chrom])
        counts.append(connection.execute("""
            SELECT chrom, subfamily, stratum_proxy, count(*) AS population_N
            FROM primary_chr GROUP BY chrom, subfamily, stratum_proxy
        """).df())
        candidates.append(connection.execute("""
            SELECT ir_id, chrom, subfamily, stratum_proxy,
                   hash(ir_id||subfamily||'20261123') AS selection_hash
            FROM primary_chr
            QUALIFY row_number() OVER (
                PARTITION BY subfamily, stratum_proxy
                ORDER BY hash(ir_id||subfamily||'20261123')
            )<=8
        """).df())
        print('reconstructed', chrom, flush=True)
    connection.close()
    chromosome_counts = pd.concat(counts, ignore_index=True)
    save_result(chromosome_counts, 'l1_sampling_frame_by_chromosome')
    design = chromosome_counts.groupby(
        ['subfamily', 'stratum_proxy'], as_index=False
    ).population_N.sum()
    selection = pd.concat(candidates, ignore_index=True)
    selection = selection.sort_values('selection_hash', kind='stable')
    selection = selection.groupby(
        ['subfamily', 'stratum_proxy'], sort=False, as_index=False
    ).head(8)
    assert not selection.duplicated('ir_id').any()
    assert selection.selection_hash.nunique() == len(selection)
    save_result(selection, 'l1_reconstructed_hash_selection')
    return design, selection


def finite_population_interval(N, n, k, alpha):
    """Equal-tail exact hypergeometric inversion for the unknown positive count."""
    if n == N:
        return k / N, k / N
    tail = alpha / 2
    lower = 0
    if k:
        lo, hi = k, N - n + k
        while lo < hi:
            middle = (lo + hi) // 2
            if hypergeom.sf(k - 1, N, middle, n) >= tail:
                hi = middle
            else:
                lo = middle + 1
        lower = lo
    upper = N
    if k < n:
        lo, hi = k, N - n + k
        while lo < hi:
            middle = (lo + hi + 1) // 2
            if hypergeom.cdf(k, N, middle, n) >= tail:
                lo = middle
            else:
                hi = middle - 1
        upper = lo
    return lower / N, upper / N


def hajek(values, weights):
    return float(np.dot(values, weights) / np.sum(weights))


def concentration_radius(strata, alpha=ALPHA):
    """Bounded-outcome Hoeffding bound, valid for nominal stratified SRSWOR.

    Sampling without replacement is dominated by with-replacement sampling for
    the convex moment-generating-function bound. Census strata contribute zero.
    This deliberately conservative bound does not plug in zero variances from
    all-success/all-failure strata or assume independent biological outcomes.
    """
    total = strata.population_N.sum()
    noncensus = strata.sample_n < strata.population_N
    variance_proxy = np.sum(
        (strata.loc[noncensus, 'population_N'] / total) ** 2
        / strata.loc[noncensus, 'sample_n']
    )
    return math.sqrt(0.5 * math.log(2 / alpha) * variance_proxy), variance_proxy


def overlap_graph(sample, threshold, shared_arm=False):
    parent = list(range(len(sample)))
    edges = []

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def match(a, b):
        overlap = max(0, min(a[1], b[1]) - max(a[0], b[0]))
        return overlap >= threshold * (a[1]-a[0]) and overlap >= threshold * (b[1]-b[0])

    records = list(sample.itertuples())
    for i, first in enumerate(records):
        a = [(first.left_start, first.left_end), (first.right_start, first.right_end)]
        for j in range(i + 1, len(records)):
            second = records[j]
            if first.chrom != second.chrom:
                continue
            b = [(second.left_start, second.left_end), (second.right_start, second.right_end)]
            linked = any(match(x, y) for x in a for y in b) if shared_arm else (
                match(a[0], b[0]) and match(a[1], b[1])
            )
            if linked:
                parent[find(j)] = find(i)
                edges.append((i, j))
    roots = [find(i) for i in range(len(records))]
    codes = {root: number for number, root in enumerate(sorted(set(roots)))}
    return np.array([codes[root] for root in roots]), edges


def audit(design, selection):
    manifest = pd.read_csv(EXP / 'data/l1_alignment_sample.tsv', sep='\t')
    scored = read_result('l1_full_arm_sequence_validation')
    original_summary = pd.read_csv(
        ARCHIVE / 'results/l1_sequence_class_summary.tsv', sep='\t'
    )
    assert len(manifest) == len(scored) == 360
    assert scored.kind.eq('L1').all()
    assert set(design.subfamily) == set(LABELS)
    assert not manifest.ir_id.duplicated().any()
    assert set(manifest.ir_id) == set(scored.ir_id) == set(selection.ir_id)
    selected_keys = selection[['ir_id', 'subfamily', 'stratum_proxy']].rename(
        columns={'stratum_proxy': 'reconstructed_proxy'}
    )
    sample = scored.merge(selected_keys, on=['ir_id', 'subfamily'], validate='one_to_one')
    assert sample.overlap_proxy.equals(sample.reconstructed_proxy)
    sample['age_group'] = sample.subfamily.map(age_group)
    sample['stratum'] = sample.subfamily + '|' + sample.overlap_proxy
    sample['positive'] = sample.sequence_substrate_class.eq('L1-dominated').astype(int)
    sample['resolved'] = sample.alignment_status.eq('supported')
    assert sample.positive.sum() == 216
    assert sample.loc[sample.positive.eq(1), 'resolved'].all()
    observed = sample.groupby(['subfamily', 'overlap_proxy']).agg(
        sample_n=('ir_id', 'size'), positive_n=('positive', 'sum'),
        resolved_n=('resolved', 'sum'), chromosome_n=('chrom', 'nunique')
    ).reset_index().rename(columns={'overlap_proxy': 'stratum_proxy'})
    design = design.merge(observed, on=['subfamily', 'stratum_proxy'], how='outer', validate='one_to_one')
    assert design.notna().all().all()
    assert design.sample_n.eq(np.minimum(8, design.population_N)).all()
    design['age_group'] = design.subfamily.map(age_group)
    design['stratum'] = design.subfamily + '|' + design.stratum_proxy
    design['inclusion_probability'] = design.sample_n / design.population_N
    design['weight'] = 1 / design.inclusion_probability
    design['raw_fraction'] = design.positive_n / design.sample_n
    design['sampling_fraction'] = design.inclusion_probability
    design['group_population_N'] = design.groupby('age_group').population_N.transform('sum')
    design['group_sample_n'] = design.groupby('age_group').sample_n.transform('sum')
    design['relative_sampling_rate'] = (design.sample_n/design.group_sample_n)/(design.population_N/design.group_population_N)
    design['selection'] = 'lowest-eight pseudorandom DuckDB hashes; without replacement'
    design['randomization_assumption'] = 'hash ordering approximates a uniform random permutation'
    save_result(design, 'l1_sampling_design')
    sample = sample.merge(
        design[['stratum', 'population_N', 'sample_n', 'inclusion_probability', 'weight']],
        on='stratum', suffixes=('_saved', '_reconstructed'), validate='many_to_one'
    )
    sample['saved_weight'] = 1 / sample.inclusion_probability_saved
    sample['saved_weight_origin'] = 'inverse stored probability; weight itself was computed by the original analysis'
    sample['reconstructed_weight'] = sample.weight
    sample['weight_difference'] = sample.saved_weight - sample.reconstructed_weight
    sample['population_count_difference'] = sample.sampling_stratum_N - sample.population_N
    assert np.allclose(sample.saved_weight, sample.reconstructed_weight, rtol=1e-12, atol=1e-9)
    assert sample.population_count_difference.eq(0).all()
    assert np.allclose(sample.inclusion_probability_saved, sample.inclusion_probability_reconstructed, rtol=1e-12)
    sample['left_arm_length'] = sample.left_end - sample.left_start
    sample['right_arm_length'] = sample.right_end - sample.right_start
    sample['left_focal_fraction'] = sample.left_bp / sample.left_arm_length
    sample['right_focal_fraction'] = sample.right_bp / sample.right_arm_length
    connection = duckdb.connect()
    connection.execute("SET memory_limit='1GB'")
    connection.execute('SET threads=1')
    connection.register('sample_keys', pa.table({'ir_id':sample.ir_id.to_list()}))
    recent_labels = ','.join("'"+label+"'" for label in LABELS[:6])
    source = EXP/'results/l1_pair_occupancy.parquet'
    label_context = connection.execute(f"""
        SELECT p.ir_id, count(DISTINCT p.subfamily) AS n_any_overlap_labels,
               bool_or(p.subfamily IN ({recent_labels})) AS has_recent_label,
               bool_or(p.subfamily NOT IN ({recent_labels})) AS has_older_label
        FROM read_parquet('{source}') p JOIN sample_keys USING(ir_id)
        GROUP BY p.ir_id
    """).df()
    connection.close()
    label_context['both_age_label_sets'] = label_context.has_recent_label & label_context.has_older_label
    save_result(label_context, 'l1_sampling_label_context')
    sample = sample.merge(label_context, on='ir_id', validate='one_to_one')
    for name, threshold, shared in [('paired80', .8, False), ('paired50', .5, False), ('shared_arm80', .8, True)]:
        codes, edges = overlap_graph(sample, threshold, shared)
        sample[f'cluster_{name}'] = codes
        edge_frame = pd.DataFrame([
            {'first_id': sample.iloc[i].ir_id, 'second_id': sample.iloc[j].ir_id,
             'first_age': sample.iloc[i].age_group, 'second_age': sample.iloc[j].age_group}
            for i, j in edges
        ], columns=['first_id', 'second_id', 'first_age', 'second_age'])
        save_result(edge_frame, f'l1_sampling_overlap_{name}')
    save_result(sample, 'l1_weight_reconstruction')

    diagnostics = []
    estimates = []
    influence = []
    contributions = []
    strata_total = len(design)
    for age in [RECENT, OLDER]:
        group = sample[sample.age_group.eq(age)].copy()
        ds = design[design.age_group.eq(age)].copy()
        N = ds.population_N.sum()
        w = group.reconstructed_weight.to_numpy()
        y = group.positive.to_numpy()
        estimate = hajek(y, w)
        n = len(group)
        ess = w.sum() ** 2 / np.dot(w, w)
        assert np.isclose(w.sum(), N)
        previous = original_summary[(original_summary.age_group==age) & (original_summary.sequence_substrate_class=='L1-dominated')].iloc[0]
        assert np.isclose(estimate, previous.design_weighted_fraction, rtol=1e-12)
        radius, variance_proxy = concentration_radius(ds)
        lower, upper = max(0, estimate-radius), min(1, estimate+radius)
        diagnostic = {
            'age_group': age, 'sampled_n': n, 'raw_positive': int(y.sum()),
            'raw_fraction': float(y.mean()), 'weighted_fraction': estimate,
            'population_N': int(N), 'sum_weights': w.sum(),
            'weight_min': w.min(), 'weight_max': w.max(), 'weight_median': np.median(w),
            'weight_cv_population': np.std(w, ddof=0)/np.mean(w),
            'weight_cv_sample': np.std(w, ddof=1)/np.mean(w),
            'kish_ESS': ess, 'ESS_fraction_of_sample': ess/n,
            'distinct_representative_ids': group.ir_id.nunique(),
            'distinct_paired_coordinates': group[['chrom','left_start','left_end','right_start','right_end']].drop_duplicates().shape[0],
            'paired80_clusters': group.cluster_paired80.nunique(),
            'paired50_clusters': group.cluster_paired50.nunique(),
            'shared_arm80_clusters': group.cluster_shared_arm80.nunique(),
            'chromosome_n': group.chrom.nunique(),
        }
        cluster_weights = group.groupby('cluster_shared_arm80').reconstructed_weight.sum()
        diagnostic['shared_arm80_cluster_weight_Kish'] = cluster_weights.sum()**2 / np.dot(cluster_weights, cluster_weights)
        for q in [.01,.05,.1,.25,.5,.75,.9,.95,.99]:
            diagnostic[f'weight_p{int(q*100):02d}'] = np.quantile(w,q)
        ranked = group.sort_values(['reconstructed_weight','ir_id'], ascending=[False,True])
        for count in [5,10]:
            top = ranked.head(count)
            diagnostic[f'top{count}_denominator_fraction'] = top.reconstructed_weight.sum()/w.sum()
            diagnostic[f'top{count}_positive_numerator_fraction'] = np.dot(top.reconstructed_weight, top.positive)/np.dot(w,y)
            diagnostic[f'top{count}_positive_count'] = int(top.positive.sum())
        diagnostics.append(diagnostic)

        ds['population_share'] = ds.population_N/N
        ds['sample_share'] = ds.sample_n/n
        ds['weighted_positive_total'] = ds.population_N*ds.raw_fraction
        ds['weighted_estimate_contribution'] = ds.population_share*ds.raw_fraction
        ds['raw_estimate_contribution'] = ds.sample_share*ds.raw_fraction
        ds['weighted_minus_raw_contribution'] = ds.weighted_estimate_contribution-ds.raw_estimate_contribution
        ds['positive_numerator_share'] = ds.weighted_positive_total/ds.weighted_positive_total.sum()
        ds['stratum_mean_variance'] = (
            (1-ds.sample_n/ds.population_N) * ds.raw_fraction*(1-ds.raw_fraction)/(ds.sample_n-1)
        )
        # Simultaneous exact finite-population intervals cover all 45 strata jointly.
        exact = [finite_population_interval(int(r.population_N), int(r.sample_n), int(r.positive_n), ALPHA/strata_total) for r in ds.itertuples()]
        ds['simultaneous_hypergeom_low'] = [v[0] for v in exact]
        ds['simultaneous_hypergeom_high'] = [v[1] for v in exact]
        contributions.append(ds)
        variance_est = np.dot(ds.population_share**2, ds.stratum_mean_variance)
        se = math.sqrt(variance_est)
        exact_low = float(ds.population_share @ ds.simultaneous_hypergeom_low)
        exact_high = float(ds.population_share @ ds.simultaneous_hypergeom_high)
        resolved = group[group.resolved]
        best_case = hajek(np.where(group.resolved, group.positive, 1), w)
        estimates.append({
            'comparison': age, 'sample_n': n, 'raw_positive': int(y.sum()),
            'raw_fraction': y.mean(), 'weighted_fraction': estimate,
            'population_N': N, 'kish_ESS': ess,
            'ci_low': lower, 'ci_high': upper,
            'ci_method': 'conservative bounded-outcome Hoeffding for nominal stratified SRSWOR',
            'variance_proxy': variance_proxy,
            'design_SE_plug_in': se,
            'normal_diagnostic_ci_low': max(0, estimate-norm.ppf(.975)*se),
            'normal_diagnostic_ci_high': min(1, estimate+norm.ppf(.975)*se),
            'simultaneous_hypergeom_ci_low': exact_low,
            'simultaneous_hypergeom_ci_high': exact_high,
            'old_chromosome_ci_low': previous.chromosome_ci_low,
            'old_chromosome_ci_high': previous.chromosome_ci_high,
            'unresolved_n': int((~group.resolved).sum()),
            'unresolved_weight_share': group.loc[~group.resolved,'reconstructed_weight'].sum()/w.sum(),
            'unresolved_all_negative_estimate': estimate,
            'unresolved_all_positive_estimate': best_case,
            'resolved_only_conditional_estimate': hajek(resolved.positive, resolved.reconstructed_weight),
            'target': 'pipeline-validated L1-dominated fraction of fixed focal-assigned representative-pair frame',
        })
        for row in group.itertuples():
            reduced = (np.dot(w,y)-row.reconstructed_weight*row.positive)/(w.sum()-row.reconstructed_weight)
            influence.append(dict(age_group=age, sensitivity='delete_one_observation_fixed_weights', identifier=row.ir_id, estimate=reduced, change=reduced-estimate, retained_n=n-1, target_change='reduced weighted sample; original estimator perturbation', weight=row.reconstructed_weight, outcome=row.positive))
            cell = ds[ds.stratum.eq(row.stratum)].iloc[0]
            new_mean = (cell.positive_n-row.positive)/(cell.sample_n-1)
            recalibrated = estimate + cell.population_share*(new_mean-cell.raw_fraction)
            influence.append(dict(age_group=age,sensitivity='delete_one_observation_recalibrated',identifier=row.ir_id,estimate=recalibrated,change=recalibrated-estimate,retained_n=n-1,target_change='original target; influence diagnostic recalibrating remaining cell to original N',weight=row.reconstructed_weight,outcome=row.positive))
        for row in ds.itertuples():
            reduced = (estimate*N-row.population_N*row.raw_fraction)/(N-row.population_N)
            influence.append(dict(age_group=age,sensitivity='delete_one_stratum',identifier=row.stratum,estimate=reduced,change=reduced-estimate,retained_n=n-row.sample_n,target_change='population excludes deleted stratum',population_share=row.population_share))
        for cutoff in [.90,.95,.99]:
            cap=np.quantile(w,cutoff)
            trimmed=np.minimum(w,cap)
            reduced=hajek(y,trimmed)
            influence.append(dict(age_group=age,sensitivity=f'weight_cap_p{int(cutoff*100)}',identifier='all',estimate=reduced,change=reduced-estimate,retained_n=n,target_change='capped-weight estimator; not unbiased for original target',cap=cap))
        for threshold in [.25,.5,.75]:
            hit=(group.resolved & group.any_L1_joint_focal_fraction.ge(threshold)).astype(int)
            reduced=hajek(hit,w)
            influence.append(dict(age_group=age,sensitivity=f'L1_aligned_fraction_ge{threshold:g}',identifier='all',estimate=reduced,change=reduced-estimate,retained_n=n,target_change='classification definition changed'))
        for label, reduced in [('unresolved_all_positive',best_case),('resolved_only',hajek(resolved.positive,resolved.reconstructed_weight))]:
            influence.append(dict(age_group=age,sensitivity=label,identifier='all',estimate=reduced,change=reduced-estimate,retained_n=n if label=='unresolved_all_positive' else len(resolved),target_change='latent-outcome upper bound' if label=='unresolved_all_positive' else 'conditional resolved subpopulation; resolution can be selective'))
        # Every stratum has eight samples. Requiring ten changes coverage to zero.
        for minimum in [8,10]:
            eligible=ds[ds.sample_n.ge(minimum)]
            kept=group[group.stratum.isin(eligible.stratum)]
            reduced=hajek(kept.positive,kept.reconstructed_weight) if len(kept) else np.nan
            influence.append(dict(age_group=age,sensitivity=f'min_stratum_n_{minimum}',identifier='all',estimate=reduced,change=reduced-estimate,retained_n=len(kept),target_change='restricted population; empty when no strata satisfy rule'))
        for metric in ['paired80','paired50','shared_arm80']:
            key=f'cluster_{metric}'
            grouped=group.groupby(key).agg(outcome=('positive','mean'))
            reduced=float(grouped.outcome.mean())
            influence.append(dict(age_group=age,sensitivity=f'equal_observed_cluster_{metric}',identifier='all',estimate=reduced,change=reduced-estimate,retained_n=len(grouped),target_change='descriptive observed-cluster average; cluster inclusion probabilities unavailable'))
        for cluster, block in group.groupby('cluster_shared_arm80'):
            kept = group[group.cluster_shared_arm80.ne(cluster)]
            removed = block.groupby('stratum').agg(removed_n=('ir_id','size'),removed_k=('positive','sum'))
            changed = ds.merge(removed, on='stratum', how='left').fillna({'removed_n':0,'removed_k':0})
            denominator = changed.sample_n-changed.removed_n
            reduced = float(np.dot(changed.population_share,(changed.positive_n-changed.removed_k)/denominator)) if denominator.gt(0).all() else np.nan
            influence.append(dict(age_group=age,sensitivity='delete_one_shared_arm_cluster_recalibrated',identifier=str(cluster),estimate=reduced,change=reduced-estimate,retained_n=len(kept),target_change='original record target; cluster influence with stratum recalibration; NA if a cell is emptied'))
        for chrom, sub in group.groupby('chrom'):
            keep=group.chrom.ne(chrom)
            reduced=hajek(group.loc[keep,'positive'],group.loc[keep,'reconstructed_weight'])
            influence.append(dict(age_group=age,sensitivity='delete_one_chromosome_fixed_weights',identifier=chrom,estimate=reduced,change=reduced-estimate,retained_n=int(keep.sum()),target_change='geographic sample perturbation; not recalibrated population estimator'))

    estimates=pd.DataFrame(estimates)
    recent=estimates[estimates.comparison.eq(RECENT)].iloc[0]
    older=estimates[estimates.comparison.eq(OLDER)].iloc[0]
    difference=recent.weighted_fraction-older.weighted_fraction
    contrast_radius=math.sqrt(.5*math.log(2/ALPHA)*(recent.variance_proxy+older.variance_proxy))
    estimates=pd.concat([estimates,pd.DataFrame([dict(
        comparison='Recent minus older', weighted_fraction=difference,
        ci_low=max(-1,difference-contrast_radius),ci_high=min(1,difference+contrast_radius),
        ci_method='conservative bounded-outcome Hoeffding contrast for nominal stratified SRSWOR',
        simultaneous_hypergeom_ci_low=recent.simultaneous_hypergeom_ci_low-older.simultaneous_hypergeom_ci_high,
        simultaneous_hypergeom_ci_high=recent.simultaneous_hypergeom_ci_high-older.simultaneous_hypergeom_ci_low,
        unresolved_all_negative_estimate=difference,
        latent_difference_identification_low=recent.unresolved_all_negative_estimate-older.unresolved_all_positive_estimate,
        latent_difference_identification_high=recent.unresolved_all_positive_estimate-older.unresolved_all_negative_estimate,
        target='difference of pipeline-validated fractions in original fixed record frames'
    )])],ignore_index=True)
    save_result(pd.DataFrame(diagnostics),'l1_weight_diagnostics')
    save_result(pd.concat(contributions,ignore_index=True),'l1_stratum_contributions')
    save_result(estimates,'l1_recomputed_estimates')
    influence = pd.DataFrame(influence)
    influence['recent_minus_older_at_this_change'] = np.where(
        influence.age_group.eq(RECENT),
        influence.estimate-older.weighted_fraction,
        recent.weighted_fraction-influence.estimate,
    )
    save_result(influence,'l1_influence_sensitivity')
    print(estimates[['comparison','sample_n','raw_positive','raw_fraction','weighted_fraction','kish_ESS','ci_low','ci_high']].to_string(index=False),flush=True)
    return design,sample,estimates


def correct_class_summary(design, sample):
    """Replace generic uncertainty fields while retaining named historical diagnostics."""
    original = pd.read_csv(ARCHIVE/'results/l1_sequence_class_summary.tsv', sep='\t')
    rows = []
    for age in [RECENT, OLDER]:
        group = sample[sample.age_group.eq(age)]
        frame = design[design.age_group.eq(age)]
        radius, _ = concentration_radius(frame)
        weights = group.reconstructed_weight.to_numpy()
        ess = weights.sum()**2 / np.dot(weights, weights)
        for classification in ['L1-dominated','mixed','incidental','unresolved']:
            previous = original[(original.age_group==age)&(original.sequence_substrate_class==classification)].iloc[0]
            hit = group.sequence_substrate_class.eq(classification).astype(int)
            point = hajek(hit, weights)
            rows.append(dict(
                age_group=age, sequence_substrate_class=classification,
                sampled=len(group), observed_count=int(hit.sum()),
                unweighted_fraction=hit.mean(), design_weighted_fraction=point,
                wilson_ci_low=np.nan, wilson_ci_high=np.nan,
                chromosome_ci_low=np.nan, chromosome_ci_high=np.nan,
                historical_raw_wilson_low=previous.wilson_ci_low,
                historical_raw_wilson_high=previous.wilson_ci_high,
                historical_geographic_low=previous.chromosome_ci_low,
                historical_geographic_high=previous.chromosome_ci_high,
                design_ci_low=max(0,point-radius),design_ci_high=min(1,point+radius),
                ci_method='conservative Hoeffding under nominal independent-stratum SRSWOR',
                kish_ESS=ess,population_N=int(frame.population_N.sum()),
                inference_target='pipeline outcome among focal-assigned catalogue representatives',
                unresolved_handling='retained as unresolved; zero in validated-positive numerator',
            ))
    save_result(pd.DataFrame(rows),'l1_sequence_class_summary')


def main():
    preserve_originals()
    if '--from-reconstruction' in sys.argv:
        counts = read_result('l1_sampling_frame_by_chromosome')
        design = counts.groupby(['subfamily','stratum_proxy'], as_index=False).population_N.sum()
        selection = read_result('l1_reconstructed_hash_selection')
    else:
        design, selection = reconstruct_frame()
    verified_design, sample, _ = audit(design, selection)
    correct_class_summary(verified_design, sample)


if __name__ == '__main__':
    main()
