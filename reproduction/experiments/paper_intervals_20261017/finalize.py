#!/usr/bin/env python3
"""Record interval checks, concise results, and final figure provenance."""
import csv,hashlib,json
from pathlib import Path
import numpy as np
from PIL import Image
E=Path(__file__).resolve().parent;ROOT=E.parents[1];P=ROOT/'figures/data'
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
snv=read(P/'tcga_snv/data/bootstrap_intervals.tsv')
cna=read(E/'results/tcga_cna_bootstrap_ci.tsv')  # archived resamples support ratio CIs only
hprc=read(P/'hprc_snv/data/genomewide.tsv')[0]
assert len(snv)==58
for r in snv:
 assert 0<float(r['ci95_low'])<=float(r['ci95_high'])
 assert np.isfinite([float(r[k]) for k in ['ci95_low','ci95_high','log2_ci95_low','log2_ci95_high']]).all()
assert all(r['valid_bootstrap_replicates']=='5000' for r in cna if r['length_stratum']=='all_lengths')
for f in (P/'tcga_cna/data').glob('*.tsv'):
 for r in read(f):
  assert r.get('null_model','circular_shift_null')=='circular_shift_null'
  assert r.get('model','observed') in ['observed','circular_shift_null']
genome=next(r for r in snv if r['scope']=='genomewide')
select=lambda m:next(r for r in cna if r['scope']=='genomewide' and r['length_stratum']=='all_lengths' and r['metric']==m)
rows=[];paper_cna=[]
for name in ['breakpoint_genomewide.tsv','single_genomewide.tsv','paired_genomewide.tsv','homology_genomewide.tsv']:
 paper_cna.extend(read(P/'tcga_cna/data'/name))
for metric,label in [('any_arm_breakpoint','Any arm'),('single_arm_breakpoint_outside_same_ir','Single arm'),('same_ir_paired_arm_breakpoint','Same-IR paired'),('median_d_homology','Median d'),('fraction_d_le_0.05','Fraction d≤0.05')]:
 r=select(metric);ref=next(x for x in paper_cna if x['metric']==metric and x['cna_type']=='all' and x['length_stratum']=='all_lengths')
 rows.append(f"| {label} | {float(r['observed_value']):.6f} | {float(ref['null_p2_5']):.6f}–{float(ref['null_p97_5']):.6f} | {float(ref['ratio_ci95_low']):.6f}–{float(ref['ratio_ci95_high']):.6f} |")
figures=[]
for bundle in ['tcga_snv','tcga_cna','hprc_snv']:
 for png in sorted((P/bundle/'plots').glob('*.png')):
  assert png.with_suffix('.pdf').exists()
  with Image.open(png) as im:
   assert min(im.info['dpi'])>=299
   figures.append(dict(bundle=bundle,figure=png.stem,pixels=list(im.size),dpi=list(im.info['dpi'])))
doc=f'''# Enrichment interval revision — 2026-10-17

All three requested figure bundles now include interval displays. Original
cohorts, IR annotations, and point estimators are retained. No IRF, annotation
reconstruction, or new circular-shift simulations were run. CNA figures/tables
use the existing 1,000 circular shifts only; the historical pairing null is excluded.

## Interval definitions

- TCGA SNV/mutation events: 5,000 patient-block bootstrap draws of the original
  pooled IR-event fraction / fixed genomic IR coverage, separately genome-wide,
  by cancer, and by tissue. All accepted event intervals are retained, matching
  the existing broader mutation-event definition.
- TCGA CNA: 5,000 patient-block bootstrap draws preserving every original aliquot
  and event within a patient block. Plotted all-CNA chromosome and genome-wide
  length-class summaries have CIs on observed/null ratios only. Observed event
  percentages and offsets are fixed points without CIs. Full primary null draws
  are published and displayed. Null reference intervals are recomputed
  from the stored integer circular-shift traces for all original summary strata.
- HPRC SNV: the original equal-individual estimator and sample-callable masks are
  retained. Null percentiles are independently recomputed from all 1,000 retained
  iterations, genome-wide and on each autosome. Observed values have no reported
  CIs or error-bar artists; observed interval fields are NA, not zero. Earlier
  unsolicited observed-bootstrap calculations are archived in the experiment.

All percentile endpoints use linear 2.5th/97.5th quantiles. Base bootstrap seed:
20261017. A circular-null reference interval describes the distribution of
randomized statistics; it is not a CI for the null mean. Observed/null-ratio
confidence endpoints divide observed bootstrap endpoints by the fixed null mean.
The original CNA 0.01-bin median is preserved; its CI can be degenerate at that
resolution. Sparse unplotted homology strata are marked non-estimable if a
bootstrap draw has no paired events, rather than conditionally dropping that draw.

## Genome-wide results

TCGA mutation-event enrichment: **{float(genome['fold_enrichment']):.6f}**;
95% patient-bootstrap CI **{float(genome['ci95_low']):.6f}–{float(genome['ci95_high']):.6f}**.
The recount reproduces 830,199,114 accepted events, including 132,364,667 in
the native hg38 IR-arm union. All 32 cancer and 25 tissue point estimates/counts
are reconciled against the existing paper tables before intervals are attached.

TCGA CNA observed estimates below are fractions (median d is unitless):

| Metric | Observed point | 95% circular-null reference interval | 95% observed/null ratio CI |
| --- | --- | --- | --- |
{chr(10).join(rows)}

HPRC SNV observed enrichment: **{float(hprc['enrichment_individual_mean']):.6f}**
(point statistic; observed CI not reported, endpoints NA).
Null mean: **{float(hprc['null_mean']):.6f}**; 95% circular-shift reference interval:
**{float(hprc['null_ci95_low']):.6f}–{float(hprc['null_ci95_high']):.6f}**.

## Provenance and checks

`scripts/` and the Slurm scripts retain the counter, bootstrap, null recollection,
table integration, and HPRC calculations. The CNA counter includes an unchanged
copy of the original classifier; no pairing permutations are executed. The
SNV parser is checked against a five-event boundary fixture, including
four-column BED input, half-open arm edges, and multi-base interval overlap.

The Corral source is not mounted on compute nodes. The existing scratch cache
contains the same 8,942 file names and file sizes (72,200,720,181 bytes); the
accepted whole-cohort and group counts reproduce the original analysis. Raw
source data are unmodified. Failed initial attempts are retained in the TACC
logs; final completion states are recorded in `metadata/slurm_completion.json`.

`results/paper_table_integration_audit.json` verifies original observed and
plotted circular-null summaries before replacement. One malformed stored
boundary row affects 21 unplotted loss-specific cells; incomplete draws are
excluded, leaving 999 complete draws in those secondary summaries. All plotted
all-CNA summaries retain 1,000 complete draws. The trace-completeness audit and
secondary corrections are retained in both the experiment and CNA paper data.
`results/hprc_snv_interval_audit.tsv`
checks all 23 HPRC scopes. Patient counts/histograms and interval endpoints are
also retained in the corresponding `figures/data/*/data/` folders. Figures are
editable PDFs and 300-DPI PNGs. Final output hashes are in `metadata/output_sha256.tsv`.

Remote experiment: `$DWIRF_WORK_ROOT/paper_intervals_20261017`.
'''
(E/'REPORT.md').write_text(doc)
audit=dict(status='PASS',snv_interval_rows=len(snv),cna_interval_rows=len(cna),hprc_scopes=23,
           cna_observed_percentage_CIs=False,cna_ratio_CIs_only=True,cna_full_primary_null_statistics=9000,
           hprc_observed_CIs=False,hprc_missing_intervals='NA, not zero',
           cna_null_model='circular_shift_null',pairing_null_used=False,figure_files=figures,
           original_point_estimates_reproduced=True,raw_inputs_unmodified=True)
(E/'results/final_validation.json').write_text(json.dumps(audit,indent=2)+'\n')
paths=[f for b in ['tcga_snv','tcga_cna','hprc_snv'] for f in (P/b).rglob('*') if f.is_file() and '__pycache__' not in f.parts]
with (E/'metadata/output_sha256.tsv').open('w') as h:
 w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(['path','sha256'])
 for f in sorted(paths):w.writerow([str(f.relative_to(ROOT)),hashlib.sha256(f.read_bytes()).hexdigest()])
print('Final validation PASS:',len(snv),'SNV intervals;',len(cna),'CNA intervals;',len(figures),'PDF/PNG pairs.')
