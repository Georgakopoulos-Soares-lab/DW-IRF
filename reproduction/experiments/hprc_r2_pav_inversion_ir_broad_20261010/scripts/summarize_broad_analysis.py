#!/usr/bin/env python3
"""Audit expanded IR mappings and summarize confidence strata without dropping calls."""
import bisect
import csv
import gzip
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1]
OLD = ROOT / 'experiments/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912'
RESULTS = OUT / 'results'
STATUSES = ('both_confident', 'one_confident', 'neither_confident')

def read(path):
    with (gzip.open(path, 'rt') if str(path).endswith('.gz') else path.open()) as handle:
        yield from csv.DictReader(handle, delimiter='\t')

def write(path, data):
    data = list(data)
    assert data, path
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(data[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)

def exact_pair(r):
    return r['chrom'], int(r['breakpoint1_0based_cut']), int(r['breakpoint2_0based_cut'])

events = {r['event_id']: r for r in read(OUT / 'compact/cohort_inversions.pass.tsv')}
maps = list(read(RESULTS / 'inversion_ir_mapping.tsv'))
by_event, by_ir = defaultdict(list), defaultdict(list)
for m in maps:
    e = events[m['event_id']]
    assert m['sample_id'] == e['sample_id'] and m['chrom'] == e['chrom']
    ls, le, rs, re = [int(m[k]) for k in ('left_start_0based', 'left_end_0based', 'right_start_0based', 'right_end_0based')]
    b1, b2 = int(e['breakpoint1_0based_cut']), int(e['breakpoint2_0based_cut'])
    assert ls <= b1 <= le and rs <= b2 <= re
    d = abs((b1-ls)/(le-ls) - (re-b2)/(re-rs))
    assert abs(d - float(m['d_homology'])) < 1e-12
    by_event[m['event_id']].append(m)
    by_ir[m['chrom'], m['ir_raw_call_id']].append(m)
by_event = dict(by_event)

def map_key(m):
    return m['event_id'], m['chrom'], m['ir_raw_call_id']

old_maps = {map_key(m): m for m in read(OLD / 'results/inversion_ir_mapping.tsv')}
conf_maps = {map_key(m): m for m in maps if events[m['event_id']]['confidence_status'] == 'both_confident'}
assert set(old_maps) == set(conf_maps)
for key in old_maps:
    for field in old_maps[key]:
        assert old_maps[key][field] == conf_maps[key][field], (key, field)

# Use the same precomputed arm union as the original analysis for any/both-arm membership.
unions = {}
for chrom in {r['chrom'] for r in events.values()}:
    path = OLD / f'metadata/ir_arm_union_bed/{chrom}_ir_arm_union.bed'
    intervals = [tuple(map(int, line.split('\t')[1:3])) for line in path.read_text().splitlines() if line]
    assert all(intervals[i][0] >= intervals[i-1][1] for i in range(1,len(intervals)))
    unions[chrom] = ([s for s, e in intervals], intervals)

def in_arm(chrom, b):
    starts, intervals = unions[chrom]
    i = bisect.bisect_right(starts, b)-1
    return i >= 0 and b <= intervals[i][1]

def source_class(s):
    tags = set(s.replace(';', ',').split(',')) - {''}
    a, f = any(t.startswith('ALNTRUNC') for t in tags), any(t.startswith('FLAG') for t in tags)
    return 'mixed_ALNTRUNC_FLAG' if a and f else ('ALNTRUNC_only' if a else ('FLAG_only' if f else 'other'))

for event_id, e in events.items():
    hit1 = in_arm(e['chrom'], int(e['breakpoint1_0based_cut']))
    hit2 = in_arm(e['chrom'], int(e['breakpoint2_0based_cut']))
    event_maps = by_event.get(event_id, [])
    e.update(any_arm=int(hit1 or hit2), both_arm=int(hit1 and hit2),
             same_ir_paired_arm=int(bool(event_maps)), n_supporting_ir_calls=len(event_maps),
             min_d_homology=min((float(m['d_homology']) for m in event_maps), default=''),
             source_class=source_class(e['call_source']))
    assert not e['same_ir_paired_arm'] or e['both_arm']
write(RESULTS / 'inversions_with_ir_and_confidence.tsv', events.values())
write(RESULTS / 'inversion_ir_mapping_with_confidence.tsv', [dict(m, confidence_status=events[m['event_id']]['confidence_status'],
      call_source=events[m['event_id']]['call_source'], genotype=events[m['event_id']]['genotype']) for m in maps])

def summarize(label, es, axis='confidence_status'):
    es = list(es)
    paired = [e for e in es if e['same_ir_paired_arm']]
    groups = defaultdict(list)
    for e in es:
        groups[e['sample_id']].append(e)
    fields = dict(group_axis=axis, group=label, n_individuals=len(groups), n_sample_records=len(es),
        n_distinct_exact_cut_pairs=len({exact_pair(e) for e in es}),
        n_paired_distinct_exact_cut_pairs=len({exact_pair(e) for e in paired}),
        n_supporting_ir_calls=len({(m['chrom'],m['ir_raw_call_id']) for e in es for m in by_event.get(e['event_id'], [])}))
    for metric in ('any_arm','both_arm','same_ir_paired_arm'):
        fields[f'{metric}_count'] = sum(e[metric] for e in es)
        fields[f'{metric}_pooled_fraction'] = sum(e[metric] for e in es)/len(es) if es else ''
        fields[f'{metric}_individual_mean_fraction'] = statistics.mean(sum(e[metric] for e in g)/len(g) for g in groups.values()) if groups else ''
    ds = [e['min_d_homology'] for e in paired]
    fields.update(paired_median_d=statistics.median(ds) if ds else '',
                  paired_fraction_d_le_0_05=sum(d<=.05 for d in ds)/len(ds) if ds else '',
                  paired_fraction_d_le_0_10=sum(d<=.10 for d in ds)/len(ds) if ds else '',
                  paired_fraction_d_le_0_20=sum(d<=.20 for d in ds)/len(ds) if ds else '',
                  median_span_bp=statistics.median(int(e['span_bp']) for e in es) if es else '')
    return fields

confidence = [summarize('all_PASS', events.values())]
confidence += [summarize(status, [e for e in events.values() if e['confidence_status']==status]) for status in STATUSES]
confidence += [summarize('not_both_confident', [e for e in events.values() if e['confidence_status']!='both_confident'])]
write(RESULTS / 'confidence_stratum_summary.tsv', confidence)
# Independent observed recount must match the enrichment runner, including weighting.
for source_path,status in [(RESULTS / 'inversion_genomewide_enrichment.tsv','all_PASS'),
                           (OLD / 'results/inversion_genomewide_enrichment.tsv','both_confident')]:
    expected = next(r for r in confidence if r['group']==status)
    for row in read(source_path):
        metric = row['metric']
        if row['size_bin']=='all_ge_50bp' and metric in ('any_arm','both_arm','same_ir_paired_arm'):
            assert int(row['pooled_positive']) == expected[f'{metric}_count']
            assert int(row['pooled_denominator']) == expected['n_sample_records']
            assert abs(float(row['observed_value'])-expected[f'{metric}_individual_mean_fraction']) < 1e-12
size_rows = []
for status in ('all_PASS', *STATUSES, 'not_both_confident'):
    es = [e for e in events.values() if status=='all_PASS' or e['confidence_status']==status or (status=='not_both_confident' and e['confidence_status']!='both_confident')]
    for size in ('all_ge_50bp', 'all_ge_1kb', '50_999bp','1kb_9999bp','10kb_99999bp','100kb_999999bp','ge_1Mb'):
        subset = [e for e in es if size=='all_ge_50bp' or (size=='all_ge_1kb' and int(e['span_bp'])>=1000) or e['size_bin']==size]
        size_rows.append(dict(confidence_status=status, **summarize(size, subset, 'size_bin')))
write(RESULTS / 'confidence_by_size_summary.tsv', size_rows)
weights = {size:sum(e['size_bin']==size for e in events.values())/len(events)
           for size in ('50_999bp','1kb_9999bp','10kb_99999bp','100kb_999999bp','ge_1Mb')}
standardized = []
for status in ('all_PASS', *STATUSES, 'not_both_confident'):
    bins = {r['group']:r for r in size_rows if r['confidence_status']==status and r['group'] in weights}
    assert all(bins[size]['n_sample_records'] for size in weights), ('Cannot standardize empty size bin', status)
    standardized.append(dict(confidence_status=status,
        pooled_paired_fraction=next(r['same_ir_paired_arm_pooled_fraction'] for r in confidence if r['group']==status),
        paired_fraction_standardized_to_all_PASS_size_distribution=sum(weights[size]*bins[size]['same_ir_paired_arm_pooled_fraction'] for size in weights),
        weights=json.dumps(weights,sort_keys=True)))
write(RESULTS / 'size_standardized_confidence_summary.tsv', standardized)
source_rows = []
for status in ('all_PASS', *STATUSES):
    for source in sorted({e['source_class'] for e in events.values()}):
        subset = [e for e in events.values() if e['source_class']==source and (status=='all_PASS' or e['confidence_status']==status)]
        source_rows.append(dict(confidence_status=status, **summarize(source, subset, 'source_class')))
write(RESULTS / 'call_source_summary.tsv', source_rows)
per_sample = []
for sid in sorted({e['sample_id'] for e in events.values()}):
    es = [e for e in events.values() if e['sample_id']==sid]
    for status in ('all_PASS', *STATUSES):
        per_sample.append(dict(sample_id=sid, **summarize(status, [e for e in es if status=='all_PASS' or e['confidence_status']==status])))
write(RESULTS / 'per_sample_confidence_summary.tsv', per_sample)

representations = defaultdict(list)
for e in events.values():
    representations[exact_pair(e)].append(e)
representation_rows = []
for (chrom,b1,b2), es in representations.items():
    representation_rows.append(dict(chrom=chrom,breakpoint1_0based_cut=b1,breakpoint2_0based_cut=b2,
        span_bp=b2-b1,n_sample_records=len(es),n_individuals=len({e['sample_id'] for e in es}),
        n_confident_records=sum(e['confidence_status']=='both_confident' for e in es),
        same_ir_paired_arm=max(e['same_ir_paired_arm'] for e in es),
        supporting_ir_ids=';'.join(sorted({m['chrom']+'|'+m['ir_raw_call_id'] for e in es for m in by_event.get(e['event_id'], [])})),
        source_classes=';'.join(sorted({e['source_class'] for e in es}))))
representation_rows.sort(key=lambda r:(-r['n_individuals'],r['chrom'],r['breakpoint1_0based_cut']))
write(RESULTS / 'exact_breakpoint_representation_support.tsv', representation_rows)

# Existing detailed annotations are reused, with coordinates checked against mapped arms.
annotations = {}
for chrom in sorted({key[0] for key in by_ir}):
    wanted = {key[1] for key in by_ir if key[0]==chrom}
    path = ROOT / f'experiments/ir_substrate_geometry_20260726/results/by_chrom/{chrom}.ir_substrate_summary.tsv.gz'
    with gzip.open(path,'rt') as handle:
        columns = next(handle).rstrip('\n').split('\t')
        raw_index = columns.index('raw_call_id')
        for line in handle:
            raw_id = line.split('\t',raw_index+1)[raw_index]
            if raw_id in wanted:
                row = dict(zip(columns,next(csv.reader([line],delimiter='\t'))))
                annotations[chrom,raw_id] = row
    print(chrom, 'annotations matched', sum(key[0]==chrom for key in annotations), flush=True)
assert set(annotations) == set(by_ir)
genes = defaultdict(list)
for line in (ROOT / 'data/t2t_hs1/annotations/GCF_009914755.1_T2T-CHM13v2.0_genes.chr.bed').read_text().splitlines():
    chrom, s, e, name = line.split('\t')[:4]
    genes[chrom].append((int(s), int(e), name))
censat = defaultdict(list)
for line in (ROOT / 'data/t2t_hs1/annotations/chm13v2.0_censat_v2.0.bed').read_text().splitlines():
    f = line.split('\t')
    if len(f)>=4 and f[0] in genes:
        censat[f[0]].append((int(f[1]),int(f[2]),f[3]))

def union_bp(intervals):
    if not intervals:
        return 0
    intervals.sort()
    s,e = intervals[0]
    total = 0
    for a,b in intervals[1:]:
        if a>e:
            total += e-s
            s,e = a,b
        else:
            e = max(e,b)
    return total+e-s

loci = []
for key, ms in by_ir.items():
    a, first = annotations[key], ms[0]
    ls,le,rs,re = [int(first[k]) for k in ('left_start_0based','left_end_0based','right_start_0based','right_end_0based')]
    assert [ls+1,le,rs+1,re] == [int(a[k]) for k in ('left_start','left_end','right_start','right_end')]
    es = [events[event_id] for event_id in sorted({m['event_id'] for m in ms})]
    assert len(es)==len(ms), 'Duplicate event/IR mapping'
    ds = [float(m['d_homology']) for m in ms]
    conf = [e for e in es if e['confidence_status']=='both_confident']
    source_counts = Counter(e['source_class'] for e in es)
    locus = dict(chrom=key[0], raw_call_id=key[1], ir_id=a['ir_id'],
        left_start_0based=ls,left_end_0based=le,right_start_0based=rs,right_end_0based=re,
        arm_len_left=le-ls,arm_len_right=re-rs,min_arm_len=min(le-ls,re-rs),spacer_len=rs-le,
        identity_pct=a['identity'],indel_pct=a['indel_pct'],n_samples=len({e['sample_id'] for e in es}),
        n_sample_events=len(es),n_distinct_exact_cut_pairs=len({exact_pair(e) for e in es}),
        n_confident_samples=len({e['sample_id'] for e in conf}),n_confident_sample_events=len(conf),
        n_one_confident_events=sum(e['confidence_status']=='one_confident' for e in es),
        n_neither_confident_events=sum(e['confidence_status']=='neither_confident' for e in es),
        new_ir_call_vs_confident=int(not conf),median_d=statistics.median(ds),
        fraction_d_le_0_05=sum(d<=.05 for d in ds)/len(ds),
        fraction_d_le_0_10=sum(d<=.10 for d in ds)/len(ds),
        n_FLAG_only_events=source_counts['FLAG_only'],n_ALNTRUNC_only_events=source_counts['ALNTRUNC_only'],
        n_mixed_ALNTRUNC_FLAG_events=source_counts['mixed_ALNTRUNC_FLAG'],
        call_sources=';'.join(sorted({e['call_source'] for e in es})),
        inversion_span_min=min(int(e['span_bp']) for e in es),inversion_span_max=max(int(e['span_bp']) for e in es),
        repeat_fraction_L=a['repeat_fraction_L'],repeat_fraction_R=a['repeat_fraction_R'],
        segdup_fraction_L=a['segdup_fraction_L'],segdup_fraction_R=a['segdup_fraction_R'],
        inverted_segdup_fraction_L=a['inverted_segdup_fraction_L'],inverted_segdup_fraction_R=a['inverted_segdup_fraction_R'],
        best_shared_te_family=a['best_shared_te_family'],
        arm_genes=';'.join(sorted({n for s,e,n in genes[key[0]] if min(e,le)>max(s,ls) or min(e,re)>max(s,rs)})),
        spacer_genes=';'.join(sorted({n for s,e,n in genes[key[0]] if min(e,rs)>max(s,le)})))
    for side,s,e in [('left',ls,le),('right',rs,re)]:
        for kind,is_ct in [('ct',True),('nonct_censat',False)]:
            locus[f'{side}_{kind}_fraction'] = union_bp([(max(s,a),min(e,b)) for a,b,n in censat[key[0]]
                if n.startswith('ct_')==is_ct and min(e,b)>max(s,a)])/(e-s)
    loci.append(locus)
loci.sort(key=lambda r:(-r['n_samples'],-r['min_arm_len'],r['chrom'],r['raw_call_id']))

# Descriptive overlap groups, not a count of independent biological loci.
parents = list(range(len(loci)))
def root(i):
    while parents[i]!=i:
        parents[i]=parents[parents[i]]
        i=parents[i]
    return i
for i,r in enumerate(loci):
    for j,t in enumerate(loci[:i]):
        if r['chrom']!=t['chrom']:
            continue
        if all(max(0,min(r[f'{arm}_end_0based'],t[f'{arm}_end_0based'])-max(r[f'{arm}_start_0based'],t[f'{arm}_start_0based']))
               >= .8*max(r[f'arm_len_{arm}'],t[f'arm_len_{arm}']) for arm in ('left','right')):
            parents[root(i)] = root(j)
group_ids = {}
for i,r in enumerate(loci):
    r['reciprocal_arm_overlap_group'] = group_ids.setdefault(root(i), f'G{len(group_ids)+1:04d}')
write(RESULTS / 'ir_call_support_and_context.tsv', loci)
write(RESULTS / 'new_ir_calls_vs_confident.tsv', [r for r in loci if r['new_ir_call_vs_confident']])
large = [r for r in loci if r['min_arm_len']>=5000 and r['n_samples']>=5]
write(RESULTS / 'large_ir_review_queue.tsv', large)
representatives, seen_groups = [], set()
for r in large:
    if r['reciprocal_arm_overlap_group'] not in seen_groups:
        representatives.append(r)
        seen_groups.add(r['reciprocal_arm_overlap_group'])
write(RESULTS / 'large_ir_group_representatives.tsv', representatives)
context_rows = []
for flag,label in [(0,'previously_supported'),(1,'newly_supported')]:
    subset = [r for r in loci if r['new_ir_call_vs_confident']==flag]
    context_rows.append(dict(group=label,n_ir_calls=len(subset),
        median_min_arm_bp=statistics.median(r['min_arm_len'] for r in subset),
        median_identity_pct=statistics.median(float(r['identity_pct']) for r in subset),
        median_carriers=statistics.median(r['n_samples'] for r in subset),
        n_both_arms_at_least_50pct_SD=sum(float(r['segdup_fraction_L'])>=.5 and float(r['segdup_fraction_R'])>=.5 for r in subset),
        n_both_arms_at_least_50pct_inverted_SD=sum(float(r['inverted_segdup_fraction_L'])>=.5 and float(r['inverted_segdup_fraction_R'])>=.5 for r in subset),
        n_both_arms_at_least_50pct_nonct_CenSat=sum(r['left_nonct_censat_fraction']>=.5 and r['right_nonct_censat_fraction']>=.5 for r in subset)))
write(RESULTS / 'ir_context_sensitivity_summary.tsv', context_rows)
assert len(by_event) == sum(e['same_ir_paired_arm'] for e in events.values())
assert set(by_event) == {m['event_id'] for m in maps}
assert sum(r['n_sample_events'] for r in loci) == len(maps)

audit = dict(pass_records=len(events),individuals=len({e['sample_id'] for e in events.values()}),
    paired_sample_records=len(by_event),mapping_rows=len(maps),supporting_ir_calls=len(by_ir),
    confident_mapping_rows_reproduced=len(old_maps),confident_mapping_reproduced_exactly=True,
    all_mapping_coordinates_and_d_verified=True,all_ir_calls_matched_existing_annotations=True,
    independent_any_both_same_ir_recounts_match_runner_and_original=True,
    distinct_exact_cut_pairs=len({exact_pair(e) for e in events.values()}),
    paired_distinct_exact_cut_pairs=len({exact_pair(events[eid]) for eid in by_event}),
    new_ir_calls=sum(r['new_ir_call_vs_confident'] for r in loci),
    reciprocal_80pct_both_arm_overlap_groups=len(group_ids),
    large_review_queue_calls=len(large),large_review_queue_new_calls=sum(r['new_ir_call_vs_confident'] for r in large),
    large_review_queue_overlap_group_representatives=len(representatives),
    min10kb_min5carrier_calls=sum(r['min_arm_len']>=10000 and r['n_samples']>=5 for r in loci),
    notes=['Records are per-individual PAV representations, not independently established mutation origins',
           'Exact cut pairs and overlap groups are descriptive; not independent alleles or biological loci',
           'No population allele frequencies inferred from sample-record counts',
           'All actual same-IR mappings retained; event-level homology summaries use minimum d',
           'Existing primary_class_t50 labels deliberately not reused because broad CenSat ct_* intervals can misclassify satellite context'])
(OUT / 'metadata/broad_analysis_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2))
