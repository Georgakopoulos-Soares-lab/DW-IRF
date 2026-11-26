#!/usr/bin/env python3
"""Read the original TCGA SV null summaries; no new simulations or event scans."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument('--source', type=Path, required=True)
parser.add_argument('--output', type=Path, required=True)
args = parser.parse_args()
root = args.source / 'results/raw'
rows = {}
seeds = {}
for path in sorted((root/'broad').glob('*.tsv')):
    if path.name == 'file_level_observed.tsv':
        continue
    with path.open() as handle:
        for r in csv.DictReader(handle, delimiter='\t'):
            if (r['model'] != 'circular_shift_null' or r['scope'] != 'genome'
                or r['orientation_stratum'] != 'all'
                or r['metric'] not in ['any_arm_breakpoint', 'both_breakpoints_in_arms']):
                continue
            key = (int(r['iteration']), r['metric'])
            assert key not in rows
            seed = int(r['seed'])
            assert seed == 20260910 + key[0]
            assert seeds.get(key[0], seed) == seed
            seeds[key[0]] = seed
            rows[key] = dict(model=r['model'], iteration=key[0], scope='genome',
                             orientation_stratum='all', metric=r['metric'],
                             tumor_weighted_value=float(r['tumor_weighted_value']),
                             pooled_positive_events=int(r['pooled_positive_events']),
                             pooled_total_events=int(r['pooled_total_events']),
                             evaluable_tumors=int(r['evaluable_tumors']))
assert len(rows) == 2000, 'Missing original broad iterations'
paired = defaultdict(lambda: dict(value=0., count=0, chroms=set(), denom=None, tumors=None))
for path in sorted((root/'paired').glob('*.stats.tsv')):
    with path.open() as handle:
        for r in csv.DictReader(handle, delimiter='\t'):
            if r['model'] != 'circular_shift_null' or r['orientation_stratum'] != 'all':
                continue
            v = paired[int(r['iteration'])]
            assert int(r['seed']) == seeds[int(r['iteration'])]
            assert r['chrom'] not in v['chroms']
            v['chroms'].add(r['chrom'])
            v['value'] += float(r['tumor_weighted_genome_contribution'])
            v['count'] += int(r['pooled_positive_events'])
            denom, tumors = int(r['pooled_total_events_global']), int(r['evaluable_tumors_genome'])
            assert v['denom'] in [None, denom] and v['tumors'] in [None, tumors]
            v['denom'], v['tumors'] = denom, tumors
assert sorted(paired) == list(range(1, 1001))
chromosomes = {f'chr{i}' for i in range(1, 23)} | {'chrX', 'chrY'}
for iteration, v in paired.items():
    assert v['chroms'] == chromosomes
    metric = 'same_ir_paired_arm_breakpoint'
    rows[iteration, metric] = dict(model='circular_shift_null', iteration=iteration,
                                   scope='genome', orientation_stratum='all', metric=metric,
                                   tumor_weighted_value=v['value'],
                                   pooled_positive_events=v['count'],
                                   pooled_total_events=v['denom'], evaluable_tumors=v['tumors'])
assert len(rows) == 3000
args.output.parent.mkdir(parents=True, exist_ok=True)
with args.output.open('w') as handle:
    writer = csv.DictWriter(handle, fieldnames=list(next(iter(rows.values()))), delimiter='\t')
    writer.writeheader()
    writer.writerows(rows[k] for k in sorted(rows))
args.output.with_suffix('.json').write_text(json.dumps(dict(
    source=str(args.source), status='PASS', iterations=1000, metric_iteration_rows=3000,
    new_simulations=0, matching_broad_and_paired_seeds_verified=True,
    aggregation='Original serialized tumor-weighted broad rates and summed per-chromosome paired genome contributions; same operation as original collector.'
), indent=2)+'\n')
print('Exported 3000 original genome-wide metric/iteration rows to', args.output)
