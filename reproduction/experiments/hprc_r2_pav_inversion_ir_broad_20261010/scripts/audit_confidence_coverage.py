#!/usr/bin/env python3
"""Measure existing dipcall-mask coverage of autosomal IR-arm vs non-arm bases."""
import csv
import importlib.util
import json
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parents[1]
OLD = ROOT / 'experiments/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912'
spec = importlib.util.spec_from_file_location('original_prepare',OLD/'scripts/prepare_inversion_events.py')
original = importlib.util.module_from_spec(spec)
spec.loader.exec_module(original)
sizes = {f[0]:int(f[1]) for line in (OLD/'metadata/chm13v2.chrom.sizes.txt').read_text().splitlines() if (f:=line.split('\t'))[0] in original.AUTOSOMES}
arms = {}
for chrom in original.AUTOSOMES:
    arms[chrom] = original.read_bed(OLD/f'metadata/ir_arm_union_bed/{chrom}_ir_arm_union.bed')[chrom]

def intersection_bp(a,b):
    i,j,total = 0,0,0
    while i<len(a) and j<len(b):
        s,e = max(a[i][0],b[j][0]), min(a[i][1],b[j][1])
        total += max(0,e-s)
        if a[i][1] <= b[j][1]:
            i += 1
        else:
            j += 1
    return total

total_bp = sum(sizes.values())
arm_bp = sum(e-s for chrom in arms for s,e in arms[chrom])
rows = []
with (OLD/'metadata/samples_used.tsv').open() as handle:
    for sample in csv.DictReader(handle,delimiter='\t'):
        sid = sample['sample_id']
        conf = original.read_bed(OLD/f'metadata/callable_bed/{sid}.CHM13v2.dipcall.bed')
        conf_bp = sum(e-s for chrom in conf for s,e in conf[chrom])
        overlap = sum(intersection_bp(arms[chrom],conf[chrom]) for chrom in arms)
        assert 0 <= overlap <= arm_bp and overlap <= conf_bp <= total_bp
        rows.append(dict(sample_id=sid,autosomal_bp=total_bp,ir_arm_union_bp=arm_bp,
            confident_autosomal_bp=conf_bp,confident_ir_arm_bp=overlap,
            fraction_autosomal_bases_confident=conf_bp/total_bp,
            fraction_ir_arm_bases_confident=overlap/arm_bp,
            fraction_non_ir_arm_bases_confident=(conf_bp-overlap)/(total_bp-arm_bp)))
with (OUT/'results/confidence_mask_genomic_coverage.tsv').open('w',newline='') as handle:
    writer = csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader();writer.writerows(rows)
summary = dict(individuals=len(rows),autosomal_bp=total_bp,ir_arm_union_bp=arm_bp,
    ir_arm_union_fraction_autosomes=arm_bp/total_bp,
    **{f'mean_{k}':statistics.mean(r[k] for r in rows) for k in rows[0] if k.startswith('fraction_')},
    notes='Base-coverage overlap of existing BEDs, using half-open base intervals. This is not endpoint-pair callability or a validation of inversion calls.')
(OUT/'metadata/confidence_mask_coverage_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
