#!/usr/bin/env python3
"""Create a report and a scientific summary plot from audited broad results."""
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parents[1]
ROOT = OUT.parents[1]
RESULTS = OUT / 'results'
PLOTS = OUT / 'plots'
PLOTS.mkdir(exist_ok=True)

def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))

conf = read(RESULTS / 'confidence_stratum_summary.tsv')
by_conf = {r['group']:r for r in conf}
size_rows = read(RESULTS / 'confidence_by_size_summary.tsv')
loci = read(RESULTS / 'ir_call_support_and_context.tsv')
review = read(RESULTS / 'large_ir_group_representatives.tsv')
enrichment = read(RESULTS / 'inversion_genomewide_enrichment.tsv')
null_audit = read(RESULTS / 'homology_null_interval_audit.tsv')
audit = json.loads((OUT / 'metadata/broad_analysis_audit.json').read_text())
std = read(RESULTS / 'size_standardized_confidence_summary.tsv')
sources = read(RESULTS / 'call_source_summary.tsv')
coverage = json.loads((OUT / 'metadata/confidence_mask_coverage_summary.json').read_text())
contexts = read(RESULTS / 'ir_context_sensitivity_summary.tsv')

labels = {'all_PASS':'All eligible PASS', 'both_confident':'Both endpoints confident',
          'one_confident':'One endpoint confident','neither_confident':'Neither endpoint confident',
          'not_both_confident':'Newly included combined'}
statuses = ('both_confident','one_confident','neither_confident')
colors = ('#347b96','#db9345','#905e96')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig, axs = plt.subplots(2,2,figsize=(12,8.5),constrained_layout=True)
ax = axs[0,0]
x = np.arange(3)
paired = np.array([int(by_conf[s]['same_ir_paired_arm_count']) for s in statuses])
total = np.array([int(by_conf[s]['n_sample_records']) for s in statuses])
ax.bar(x,paired,color=colors,label='Opposite arms of the same IR')
ax.bar(x,total-paired,bottom=paired,color='#d9dde1',label='Other inversions')
for i,(p,t) in enumerate(zip(paired,total)):
    ax.text(i,t+80,f'{t:,}',ha='center',fontsize=10)
    ax.text(i,p/2,f'{p:,}\n({p/t:.1%})',ha='center',va='center',color='white',fontsize=9)
ax.set_xticks(x,['Both confident','One confident','Neither confident'])
ax.set_ylabel('Individual-level PAV records')
ax.set_ylim(0,max(total)*1.22)
ax.set_title('A  Confidence annotation and observed IR support',loc='left',fontweight='bold')
ax.legend(frameon=False,fontsize=8,loc='upper left')

ax = axs[0,1]
bins = ('50_999bp','1kb_9999bp','10kb_99999bp','100kb_999999bp','ge_1Mb')
for status,color in zip(statuses,colors):
    rows = {r['group']:r for r in size_rows if r['confidence_status']==status}
    y = [100*float(rows[b]['same_ir_paired_arm_pooled_fraction']) for b in bins]
    ax.plot(range(5),y,'o-',color=color,label=labels[status].replace(' endpoints','').replace(' endpoint',''))
ax.set_xticks(range(5),['50–999 bp','1–9.9 kb','10–99 kb','100–999 kb','≥1 Mb'])
ax.set_ylim(0,100)
ax.set_ylabel('Records with same-IR opposite-arm support (%)')
ax.set_title('B  Pooled observed fractions by inversion size',loc='left',fontweight='bold')
ax.legend(frameon=False,fontsize=8)

ax = axs[1,0]
new = [int(r['new_ir_call_vs_confident']) for r in loci]
carrier_all = [int(r['n_samples']) for r in loci]
carrier_conf = [int(r['n_confident_samples'])+1 for r in loci]
for flag,color,label in [(0,'#347b96','Previously supported IR calls'),(1,'#db9345','Newly supported IR calls')]:
    inds = [i for i,n in enumerate(new) if n==flag]
    ax.scatter([carrier_conf[i] for i in inds],[carrier_all[i] for i in inds],s=18,alpha=.65,color=color,label=label)
ax.set_xscale('log');ax.set_yscale('log')
ax.set_xlabel('Distinct carriers in both-confident subset + 1')
ax.set_ylabel('Distinct carriers in all eligible PASS records')
ax.set_title('C  Per-IR carrier support',loc='left',fontweight='bold')
ax.legend(frameon=False,fontsize=8)

ax = axs[1,1]
metrics = ('any_arm','both_arm','same_ir_paired_arm')
er = {r['metric']:r for r in enrichment if r['size_bin']=='all_ge_50bp'}
obs = np.array([100*float(er[m]['observed_value']) for m in metrics])
means = np.array([100*float(er[m]['null_mean']) for m in metrics])
lo = np.array([100*float(er[m]['null_ci_2.5']) for m in metrics])
hi = np.array([100*float(er[m]['null_ci_97.5']) for m in metrics])
ax.bar(np.arange(3)-.19,obs,width=.38,label='Observed',color='#347b96')
ax.bar(np.arange(3)+.19,means,width=.38,label='Whole-autosome null',color='#a6adb4')
ax.errorbar(np.arange(3)+.19,means,yerr=[means-lo,hi-means],fmt='none',color='#555555',capsize=3)
for i,v in enumerate(obs):
    ax.text(i-.19,v+1,f'{v:.1f}',ha='center',fontsize=9)
for i,v in enumerate(means):
    ax.text(i+.19,hi[i]+1,f'{v:.2f}',ha='center',fontsize=9)
ax.set_xticks(range(3),['Any arm','Both arms','Same IR, opposite arms'])
ax.set_ylabel('Mean within-individual proportion (%)')
ax.set_title('D  Broader cohort and linked spatial null',loc='left',fontweight='bold')
ax.legend(frameon=False,fontsize=8)
ax.set_ylim(0,max(obs)*1.22)
fig.suptitle('HPRC2 PASS inversions: confidence-mask sensitivity',fontsize=16,fontweight='bold')
fig.savefig(PLOTS/'broad_inversion_summary.png',dpi=190)
fig.savefig(PLOTS/'broad_inversion_summary.pdf')
plt.close(fig)

def pct(x):
    return f'{float(x):.1%}'

def table(headers, rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join('---' for _ in headers)+' |']+
        ['| '+' | '.join(str(c).replace('|','/') for c in row)+' |' for row in rows])

allpass,old,added = [by_conf[k] for k in ('all_PASS','both_confident','not_both_confident')]
conf_table = table(['Records','N','Exact cut pairs','Same-IR paired records','Pooled paired fraction','Individual mean','Supporting IR calls'],
    [[labels[r['group']],f"{int(r['n_sample_records']):,}",f"{int(r['n_distinct_exact_cut_pairs']):,}",
      f"{int(r['same_ir_paired_arm_count']):,}",pct(r['same_ir_paired_arm_pooled_fraction']),
      pct(r['same_ir_paired_arm_individual_mean_fraction']),r['n_supporting_ir_calls']] for r in conf])
null_table = table(['Metric','Observed individual mean','Null mean','Fold over null','Empirical P'],
    [[{'any_arm':'Any arm','both_arm':'Both arms','same_ir_paired_arm':'Opposite arms of same IR'}[m],pct(er[m]['observed_value']),
      pct(er[m]['null_mean']),f"{float(er[m]['observed_over_null_mean']):.2f}",f"{float(er[m]['empirical_p']):.4g}"] for m in metrics])
std_table = table(['Confidence stratum','Raw pooled paired fraction','Standardized to all-PASS size distribution'],
    [[labels[r['confidence_status']],pct(r['pooled_paired_fraction']),pct(r['paired_fraction_standardized_to_all_PASS_size_distribution'])] for r in std])

def locus_row(r):
    genes = r['arm_genes'] or '—'
    spacer = r['spacer_genes'] or '—'
    if len(genes)>115: genes=genes[:112]+'…'
    if len(spacer)>100: spacer=spacer[:97]+'…'
    return [f"{r['chrom']}:{int(r['left_start_0based'])+1:,}–{int(r['right_end_0based']):,}",
      r['ir_id'],f"{int(r['arm_len_left'])/1000:.1f}/{int(r['arm_len_right'])/1000:.1f}; {int(r['spacer_len'])/1000:.1f}",
      f"{float(r['identity_pct']):.2f}",f"{r['n_samples']} / {r['n_confident_samples']}",
      r['n_distinct_exact_cut_pairs'],f"{float(r['median_d']):.4f}",
      'New' if int(r['new_ir_call_vs_confident']) else 'Existing',
      f"FLAG {r['n_FLAG_only_events']}; ALNTRUNC {r['n_ALNTRUNC_only_events']}; mixed {r['n_mixed_ALNTRUNC_FLAG_events']}",
      genes+'; spacer: '+spacer]

queue_table = table(['Human span (1-based inclusive)','IR ID','L/R arm; spacer (kb)','Identity (%)','Carriers all/confident','Exact cut pairs','Median d','Support status','Call-source records','Genes/context'],
    [locus_row(r) for r in review[:20]])
new_review = [r for r in review if int(r['new_ir_call_vs_confident'])]
new_table = table(['Human span (1-based inclusive)','IR ID','L/R arm; spacer (kb)','Identity (%)','Carriers all/confident','Exact cut pairs','Median d','Support status','Call-source records','Genes/context'],
    [locus_row(r) for r in new_review[:15]])

homology = next(r for r in null_audit if r['size_bin']=='all_ge_50bp' and r['metric']=='median_d')
source_table = table(['Stratum','Source class','Records','Paired records','Pooled paired fraction'],
    [[labels[r['confidence_status']],r['group'],r['n_sample_records'],r['same_ir_paired_arm_count'],
      pct(r['same_ir_paired_arm_pooled_fraction']) if r['same_ir_paired_arm_pooled_fraction'] else '—'] for r in sources])
context_table = table(['IR support set','Calls','Median minimum arm (kb)','Median identity (%)','Both arms ≥50% inverted SD','Both arms ≥50% non-ct CenSat'],
    [[r['group'].replace('_',' '),r['n_ir_calls'],f"{float(r['median_min_arm_bp'])/1000:.1f}",
      f"{float(r['median_identity_pct']):.1f}",r['n_both_arms_at_least_50pct_inverted_SD'],
      r['n_both_arms_at_least_50pct_nonct_CenSat']] for r in contexts])

report = f'''# Broader HPRC2 inversion analysis — 2026-10-10

All **{int(allpass['n_sample_records']):,} eligible individual-level PASS PAV inversion records** were analyzed using the existing human IR catalogue. Dipcall membership was retained as an endpoint annotation, rather than used to exclude records. The original {int(old['n_sample_records']):,}-record subset and its {audit['confident_mapping_rows_reproduced']:,} mapping rows were reproduced exactly.

The broader cohort supports **{audit['supporting_ir_calls']:,} IR calls**, including **{audit['new_ir_calls']:,} with no supporting records in the original both-confident subset**. These are catalogue calls, not an assertion of that many independent biological loci. There are {audit['paired_sample_records']:,} paired-arm records, with {audit['paired_distinct_exact_cut_pairs']:,} distinct exact cut pairs. Exact cut pairs are coordinate representations and do not establish independent alleles or mutational origins.

## Confidence-mask sensitivity

{conf_table}

The same IR call can occur in several confidence strata, so supporting-call counts do not add across rows. Exact cut pairs can also recur across strata in different individuals. The primary individual-weighted cohort statistic differs from the pooled fraction because every contributing individual receives equal weight.

The newly included combined subset contains {int(added['same_ir_paired_arm_count']):,} paired-arm records. Confidence-region exclusion therefore changes both carrier support at known IR calls and the set of IR calls with observed inversion support. It does not establish that all newly included calls are reliable, or that every excluded record lies in a duplicated region.

An independent overlap of the existing BEDs measures the mask's coverage directly. Averaged across 231 individuals, dipcall confidence masks cover **{coverage['mean_fraction_autosomal_bases_confident']:.1%} of autosomal bases**, **{coverage['mean_fraction_ir_arm_bases_confident']:.1%} of bases in the IR-arm union**, and **{coverage['mean_fraction_non_ir_arm_bases_confident']:.1%} of bases outside that union**. The arm union comprises {coverage['ir_arm_union_bp']:,} bp ({coverage['ir_arm_union_fraction_autosomes']:.1%} of autosomes). Thus IR-arm bases are disproportionately outside these masks. This measures base coverage, not joint endpoint callability, inversion-call accuracy, or causation. Per-individual values are in [confidence_mask_genomic_coverage.tsv](results/confidence_mask_genomic_coverage.tsv).

{std_table}

Standardization uses the five existing inversion-size bins and the complete PASS cohort's bin weights. It is a descriptive sensitivity check; it does not control local mapping ambiguity or other ascertainment differences. Detailed bin counts are in [confidence_by_size_summary.tsv](results/confidence_by_size_summary.tsv).

Among paired-arm records, the fraction with `d≤0.05` is {float(old['paired_fraction_d_le_0_05']):.1%} in the both-confident subset, {float(added['paired_fraction_d_le_0_05']):.1%} among newly included records, and {float(allpass['paired_fraction_d_le_0_05']):.1%} overall. Thus the broader set adds substantial support but has less uniform geometric breakpoint correspondence.

{context_table}

These are call-level summaries, so overlapping/nested calls are not independent observations. Many newly supported calls occupy satellite-rich or otherwise complex repeat sequence, and their median arm identity is lower. Broader discovery should therefore retain confidence, call source, homology, and sequence context as review flags rather than treating all 772 calls as equally suitable case studies. Non-`ct_*` CenSat overlap is measured directly from the existing annotation, separately from broad `ct_*` intervals.

## Spatial enrichment

{null_table}

These are equal-individual means from 1,000 whole-autosome linked shifts, preserving each inversion's sample, chromosome, linear span, and size bin. The original analysis restricted shifted endpoints to individual dipcall masks; its fold enrichment and these broader fold enrichments use different domains and should not be compared as if only the observed denominator changed. The whole-autosome null is a spatial baseline, not a complete model of variant ascertainment or a causal test of IR-mediated inversion.

Conditional homologous-offset statistics are calculated only when a shifted event hits opposite arms of the same catalogue IR. Across 1,000 iterations, the all-size null contains {int(homology['null_same_IR_event_matches_across_1000']):,} such matches; {homology['null_iterations_with_defined_statistic']} iterations have defined all-size statistics. All stored homology null statistics were independently recomputed from event traces. Sparse size-bin support and Monte Carlo intervals are retained in [homology_null_interval_audit.tsv](results/homology_null_interval_audit.tsv). The `d` statistic measures relative breakpoint positions along reversed arms; it does not resolve a junction sequence or prove NAHR.

![Broader inversion analysis](plots/broad_inversion_summary.png)

Panels A and B show pooled record counts/fractions; C shows distinct individuals per IR call; D uses equal-individual cohort means. Error bars in D show the 2.5th–97.5th percentiles of randomized iterations, not confidence intervals for the observed rate.

## Human IR review queue

The full result contains every supporting IR call. For practical review, {audit['large_review_queue_calls']} calls meet both-arms ≥5 kb and ≥5 supporting individuals; {audit['large_review_queue_new_calls']} of these are newly supported. Descriptive ≥80% reciprocal-both-arm overlap grouping yields {audit['large_review_queue_overlap_group_representatives']} representatives among these calls. The following is ordered by distinct carriers, then minimum arm length. It is a human-evidence review queue, not a cross-species case-study ranking.

{queue_table}

Carriers are individuals with at least one mapped non-reference PAV record. The all/confident carrier counts are not allele frequencies. Multiple cut pairs or carriers do not prove recurrent independent inversion origins. Gene names are positional annotation only.

Newly supported large-IR representatives, using the same thresholds:

{new_table}

Full coordinates, all supporting mappings, source categories, confidence status, repeat/SD context, and genes are available in the linked tables below. Group representatives can conceal alternative nested IR architectures; all calls remain available in the complete table. Broad `ct_*` CenSat annotations are separated from non-`ct_*` satellite intervals and are not treated as proof of satellite dominance.

## PAV source sensitivity

{source_table}

Source classes summarize the retained PAV `call_source` tags. Alignment-truncation calls are not experimentally resolved junctions. FLAG-based calls also retain their confidence annotations; this analysis does not independently validate their accuracy. A record with both ALNTRUNC and FLAG tags is classified as mixed.

## Deliverables and validation

- [All 14,928 records with confidence and IR annotations](results/inversions_with_ir_and_confidence.tsv)
- [All opposite-arm mappings, including confidence status](results/inversion_ir_mapping_with_confidence.tsv)
- [Every supported IR call with carrier counts and existing genomic context](results/ir_call_support_and_context.tsv)
- [Newly supported IR calls](results/new_ir_calls_vs_confident.tsv)
- [Large-IR review queue, all calls](results/large_ir_review_queue.tsv)
- [Large-IR review queue, overlap-group representatives](results/large_ir_group_representatives.tsv)
- [Exact breakpoint representations and carrier counts](results/exact_breakpoint_representation_support.tsv)
- [Confidence-stratum summary](results/confidence_stratum_summary.tsv)
- [Broader genomewide enrichment](results/inversion_genomewide_enrichment.tsv)
- [Mapping/annotation validation](metadata/broad_analysis_audit.json)
- [Methods and reproduction](README.md)

Completed Vista job: 1064031. All 1,000 null iterations completed on chr1–22. Original confidence-filtered records and mappings reproduced exactly; every new mapping passed opposite-arm coordinate and `d` checks; every supported IR call matched its existing annotation geometry; the null event trace reproduced all stored homologous-offset statistics. The original experiment and paper inputs were preserved. No IRF run was performed.

Case-study selection remains deferred. The broader review queue is the starting point for choosing which loci warrant the existing seven-species structural comparison.
'''
for folder in ('results','metadata','plots'):
    report = report.replace(f']({folder}/', f']({OUT}/{folder}/')
report = report.replace('](README.md)',f']({OUT}/README.md)')
(OUT / 'REPORT.md').write_text(report)
print('Wrote REPORT.md and plots/broad_inversion_summary.{png,pdf}')
