#!/usr/bin/env python3
"""Reuse compact PAV extracts, retaining confidence membership as annotation."""
import csv
import gzip
import hashlib
import importlib.util
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OLD = ROOT / 'experiments/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912'
OUT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('prepare_original', OLD / 'scripts/prepare_inversion_events.py')
original = importlib.util.module_from_spec(spec)
spec.loader.exec_module(original)

def read(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

def write(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

samples = read(OLD / 'metadata/samples_used.tsv')
sizes = {r.split('\t')[0]: int(r.split('\t')[1]) for r in (OLD / 'metadata/chm13v2.chrom.sizes.txt').read_text().splitlines()}
counts = Counter()
events, sources = [], []
for sample in sorted(samples, key=lambda r: int(r['sample_index'])):
    sid = sample['sample_id']
    path = OLD / f'compact/per_sample/{sid}.pav_inversions.tsv.gz'
    bed = OLD / f'metadata/callable_bed/{sid}.CHM13v2.dipcall.bed'
    confident = original.read_bed(bed)
    for src in (path, bed):
        sources.append(dict(path=str(src.relative_to(ROOT)), sha256=hashlib.sha256(src.read_bytes()).hexdigest()))
    for row in read(path):
        counts['extracted_autosomal_inv_records'] += 1
        assert row['sample_id'] == sid and row['svtype'] == 'INV' and row['chrom'] in original.AUTOSOMES
        if row['filter'] != 'PASS':
            counts['excluded_nonpass'] += 1
            continue
        if not original.nonreference(row['genotype']):
            counts['excluded_reference_or_missing_genotype'] += 1
            continue
        if int(row['span_bp']) < 50:
            counts['excluded_under_50bp'] += 1
            continue
        chrom = row['chrom']
        b1, b2 = int(row['breakpoint1_0based']), int(row['breakpoint2_0based'])
        assert 0 <= b1 < b2 <= sizes[chrom] and b2-b1 == int(row['span_bp'])
        c1 = original.cut_in_intervals(b1, confident[chrom])
        c2 = original.cut_in_intervals(b2, confident[chrom])
        status = 'both_confident' if c1 and c2 else ('one_confident' if c1 or c2 else 'neither_confident')
        counts[status] += 1
        output = dict(event_id=f"{sid}:{row['record_id']}", sample_index=sample['sample_index'],
                      sample_id=sid, chrom=chrom, breakpoint1_0based_cut=b1,
                      breakpoint2_0based_cut=b2, span_bp=row['span_bp'], size_bin=row['size_bin'])
        output.update({key: row[key] for key in original.OUTPUT_FIELDS if key in row and key not in output})
        output.update(breakpoint1_confident=int(c1), breakpoint2_confident=int(c2), confidence_status=status)
        events.append(output)

events.sort(key=lambda r: (int(r['sample_index']), int(r['chrom'][3:]), int(r['breakpoint1_0based_cut']), r['record_id']))
assert len({r['event_id'] for r in events}) == len(events)
old = {r['event_id']: r for r in read(OLD / 'compact/cohort_inversions.primary.tsv')}
new_confident = {r['event_id']: r for r in events if r['confidence_status'] == 'both_confident'}
assert set(old) == set(new_confident)
for event_id in old:
    for key in original.OUTPUT_FIELDS:
        assert str(old[event_id][key]) == str(new_confident[event_id][key]), (event_id, key)
assert len(events) == 14928 and len(old) == 4738 and len(samples) == 231
write(OUT / 'compact/cohort_inversions.pass.tsv', events)
write(OUT / 'metadata/input_checksums.tsv', sources)
write(OUT / 'metadata/samples_used.tsv', samples)
(OUT / 'metadata/chm13v2.chrom.sizes.txt').write_bytes((OLD / 'metadata/chm13v2.chrom.sizes.txt').read_bytes())
(OUT / 'metadata/ir_catalog_manifest.tsv').write_bytes((OLD / 'metadata/ir_catalog_manifest.tsv').read_bytes())
(OUT / 'metadata/event_preparation_summary.json').write_text(json.dumps(dict(
    counts=counts, individuals=len(samples), retained_pass_records=len(events),
    filtered_subset_reproduced_exactly=True,
    filter='PAV INV; PASS; non-reference genotype; SVLEN >= 50 bp; chr1-22; HG002 excluded; no confidence-region exclusion',
    confidence_annotation='Both BED boundaries included as valid cut sites, matching the existing analysis; whole inversion not required confident',
    provenance='Existing per-sample compact extracts and existing individual dipcall BEDs; no VCF download or IRF rerun',
), indent=2)+'\n')
print(json.dumps(dict(counts), indent=2))
