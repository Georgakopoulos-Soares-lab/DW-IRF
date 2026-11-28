#!/usr/bin/env python3
"""Derive disjoint both-arm categories from matched existing event statistics.

No IR search, annotation rebuild, new null simulations, or subtraction of
percentile endpoints. Same-IR opposite-arm events are a subset of both-arm
events, so the complement is obtained within each original null iteration.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
PAPER = ROOT / 'figures/data'
METRICS = ['any_arm_breakpoint',
           'both_breakpoints_in_arms_without_same_ir_pair',
           'same_ir_paired_arm_breakpoint']
LABELS = ['Any IR, any arm', 'Both breakpoints in arms, no same-IR pair',
          'Same IR, opposite arms']
DEFINITIONS = {
    METRICS[0]: 'At least one linked breakpoint overlaps any catalogue IR arm.',
    METRICS[1]: ('Both linked breakpoints overlap IR arm sequence, and no catalogue '
                 'IR supports the event in its opposite arms. Includes same-arm '
                 'hits and different-IR hits lacking any opposite-arm same-IR match.'),
    METRICS[2]: ('At least one catalogue IR supports one breakpoint in each of its '
                 'opposite arms. Event counted once regardless of mapping count.'),
}


def read(path):
    return pd.read_csv(path, sep='\t')


def subtract_matched(any_value, both_value, paired_value, atol=1e-12):
    any_value, both_value, paired_value = map(np.asarray, (any_value, both_value, paired_value))
    assert np.isfinite([any_value, both_value, paired_value]).all()
    assert np.all(paired_value >= -atol)
    assert np.all(paired_value <= both_value + atol)
    assert np.all(both_value <= any_value + atol)
    complement = both_value - paired_value
    assert np.all(complement >= -atol)
    assert np.allclose(complement + paired_value, both_value, atol=atol, rtol=0)
    return [any_value, complement, paired_value]


def derive(bundle, sv_iterations=None):
    data = PAPER / bundle / 'data'
    sources = []
    def load(path):
        path = path.resolve()
        sources.append(path)
        return read(path)
    if bundle == 'tcga_cna':
        raw = load(data / 'primary_circular_null_draws.tsv')
        raw = raw[raw.metric.isin(['any_arm_breakpoint', 'both_breakpoints_in_arms',
                                   'same_ir_paired_arm_breakpoint'])]
        assert set(raw.null_model) == {'circular_shift_null'}
        rate = raw.pivot(index='iteration', columns='metric', values='null_value')
        counts = raw.pivot(index='iteration', columns='metric', values='numerator')
        denom = raw.pivot(index='iteration', columns='metric', values='denominator')
        assert (denom.eq(denom.iloc[:, 0], axis=0)).all().all()
        assert np.allclose(counts / denom, rate, rtol=0, atol=1e-15)
        genome = load(data / 'breakpoint_genomewide.tsv')
        paired = load(data / 'paired_genomewide.tsv')
        genome = pd.concat([genome, paired], ignore_index=True)
        genome = genome[(genome.cna_type == 'all') & (genome.length_stratum == 'all_lengths')]
        genome = genome.set_index('metric')
        names = ['any_arm_breakpoint', 'both_breakpoints_in_arms', 'same_ir_paired_arm_breakpoint']
        point = genome.loc[names, 'observed_fraction'].to_numpy()
        n = genome.loc[names, 'observed_event_count'].to_numpy(dtype=int)
        totals = genome.loc[names, 'observed_total_cna_count'].to_numpy(dtype=int)
        assert len(set(totals)) == 1
        assert np.allclose(point, n / totals, rtol=0, atol=1e-15)
        weighting = 'event-pooled fraction; original aliquot records retained'
    elif bundle == 'hprc_inversions':
        raw = load(data / 'circular_shift_null_iterations.tsv.gz')
        raw = raw[(raw.scope == 'genome') & (raw.size_bin == 'all_ge_50bp')]
        rate = raw.pivot(index='iteration', columns='metric', values='cohort_value')
        counts = raw.pivot(index='iteration', columns='metric', values='pooled_positive')
        denom = raw.pivot(index='iteration', columns='metric', values='pooled_denominator')
        names = ['any_arm', 'both_arm', 'same_ir_paired_arm']
        assert denom[names].eq(denom[names[0]], axis=0).all().all()
        contributions = raw.pivot(index='iteration', columns='metric', values='individuals_contributing')
        assert contributions[names].eq(contributions[names[0]], axis=0).all().all()
        per_sample = load(data / 'per_sample.tsv')
        per_sample = per_sample[per_sample.size_bin == 'all_ge_50bp']
        sample_n = per_sample.pivot(index='sample_id', columns='metric', values='positive_events')[names]
        sample_d = per_sample.pivot(index='sample_id', columns='metric', values='denominator_events')[names]
        assert sample_d.eq(sample_d[names[0]], axis=0).all().all()
        subtract_matched(*(sample_n[k].to_numpy() for k in names), atol=0)
        point = (sample_n / sample_d).mean().to_numpy()
        n = sample_n.sum().to_numpy(dtype=int)
        totals = sample_d.sum().to_numpy(dtype=int)
        genome = load(data / 'genomewide.tsv').set_index(['size_bin', 'metric'])
        assert np.allclose(point, [genome.loc[('all_ge_50bp', k), 'observed_value'] for k in names], atol=1e-14, rtol=0)
        weighting = 'equal individual weight; original >=50 bp cohort and callable restrictions'
    else:
        assert sv_iterations is not None and sv_iterations.exists(), 'TCGA SV requires matched original null iterations'
        raw = load(sv_iterations)
        assert set(raw.model) == {'circular_shift_null'}
        assert set(raw.scope) == {'genome'} and set(raw.orientation_stratum) == {'all'}
        rate = raw.pivot(index='iteration', columns='metric', values='tumor_weighted_value')
        counts = raw.pivot(index='iteration', columns='metric', values='pooled_positive_events')
        denom = raw.pivot(index='iteration', columns='metric', values='pooled_total_events')
        names = ['any_arm_breakpoint', 'both_breakpoints_in_arms', 'same_ir_paired_arm_breakpoint']
        assert denom[names].eq(denom[names[0]], axis=0).all().all()
        contributions = raw.pivot(index='iteration', columns='metric', values='evaluable_tumors')
        assert contributions[names].eq(contributions[names[0]], axis=0).all().all()
        genome = pd.concat([load(data / 'any_arm.tsv'), load(data / 'paired_arm.tsv')])
        genome = genome[(genome.scope == 'genome') & (genome.orientation_stratum == 'all')].set_index('metric')
        point = genome.loc[names, 'observed_tumor_weighted_value'].to_numpy()
        n = genome.loc[names, 'observed_pooled_positive_events'].to_numpy(dtype=int)
        totals = genome.loc[names, 'observed_pooled_total_events'].to_numpy(dtype=int)
        weighting = 'equal tumor weight after averaging callsets within tumor; original stored precision'
        # Reconcile original null means and percentiles before deriving a new metric.
        for name in names:
            assert np.isclose(rate[name].mean(), genome.loc[name, 'null_mean'], atol=1e-12, rtol=0)
            assert np.allclose(np.quantile(rate[name], [.025, .975]), genome.loc[name, ['null_p2_5', 'null_p97_5']].to_numpy(dtype=float), atol=1e-12, rtol=0)
    names = ['any_arm', 'both_arm', 'same_ir_paired_arm'] if bundle == 'hprc_inversions' else ['any_arm_breakpoint', 'both_breakpoints_in_arms', 'same_ir_paired_arm_breakpoint']
    assert list(rate.index) == list(range(1, 1001))
    assert len(set(totals)) == 1
    null_values = subtract_matched(*(rate[k].to_numpy() for k in names))
    null_counts = subtract_matched(*(counts[k].to_numpy(dtype=int) for k in names), atol=0)
    observed = subtract_matched(*point)
    observed_counts = subtract_matched(*n, atol=0)
    summaries, draws = [], []
    for metric, label, value, count, values, integer_counts in zip(METRICS, LABELS, observed, observed_counts, null_values, null_counts):
        lo, hi = np.quantile(values, [.025, .975], method='linear')
        summaries.append(dict(metric=metric, label=label, observed_value=float(value),
                              observed_event_count=int(count), observed_total_count=int(totals[0]),
                              null_mean=values.mean(), null_p2_5=lo, null_p97_5=hi,
                              observed_to_expected_ratio=float(value)/values.mean(),
                              p_empirical_upper=(1+int((values >= value).sum()))/1001,
                              null_iterations=1000, aggregation=weighting,
                              observed_ci95_low='NA', observed_ci95_high='NA'))
        for it, null_value, null_count in zip(rate.index, values, integer_counts):
            draws.append(dict(null_model='circular_shift_null', iteration=it, metric=metric,
                              null_value=null_value, pooled_positive=int(null_count),
                              pooled_denominator=int(totals[0])))
    pd.DataFrame(summaries).to_csv(data/'breakpoint_categories.tsv', sep='\t', index=False)
    pd.DataFrame(draws).to_csv(data/'breakpoint_categories_null_draws.tsv', sep='\t', index=False)
    provenance = dict(status='PASS', definitions=DEFINITIONS,
                      relationships='Any-arm is inclusive. Both-arm without same-IR pair and same-IR opposite-arm are disjoint and sum to both-arm, not to any-arm.',
                      multi_mapping_policy='Any valid opposite-arm same-IR match assigns event to paired, excluding it from the both-arm complement.',
                      null_method='Subtract matched both-arm and paired statistics within each original iteration, then take linear 2.5th/97.5th percentiles. Never subtract interval endpoints.',
                      new_simulations=0, pairing_null_used=False,
                      original_estimators_preserved=True, observed_intervals='NA; no artists',
                      original_sources={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    (data/'breakpoint_category_definitions.json').write_text(json.dumps(provenance, indent=2)+'\n')
    print(bundle, [(r['label'], round(r['observed_value']*100, 5), round(r['null_mean']*100, 5)) for r in summaries])


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--bundle', choices=['tcga_cna', 'hprc_inversions', 'tcga_sv'], action='append')
    parser.add_argument('--sv-iterations', type=Path)
    args = parser.parse_args()
    for bundle in args.bundle or ['tcga_cna', 'hprc_inversions']:
        derive(bundle, args.sv_iterations)
