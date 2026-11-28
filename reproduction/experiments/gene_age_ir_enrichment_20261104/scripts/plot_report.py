"""Two compact scientific figures and an explicit reproduction audit report."""
import sys
sys.dont_write_bytecode=True
from settings import *
import json,hashlib
from datetime import datetime,timezone
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

def read(name):return pd.read_csv(EXP/f'results/{name}.tsv',sep='\t')
def ptext(p):return 'NA' if pd.isna(p) else '<1e-300' if p==0 else f'{p:.3g}'
def fmt(x):
    if pd.isna(x):return 'NA'
    if isinstance(x,(int,np.integer)):return f'{x:,}'
    if isinstance(x,(float,np.floating)):return f'{x:.3g}' if 0<abs(x)<.001 else f'{x:.3f}'.rstrip('0').rstrip('.')
    return str(x).replace('|',' / ')
def table(frame,columns):
    return '\n'.join(['| '+' | '.join(columns.values())+' |','| '+' | '.join(['---']*len(columns))+' |']+['| '+' | '.join(fmt(r[k])for k in columns)+' |'for _,r in frame.iterrows()])
def save(fig,name):
    fig.savefig(EXP/f'plots/{name}.pdf',bbox_inches='tight');fig.savefig(EXP/f'plots/{name}.png',dpi=300,bbox_inches='tight');plt.close(fig)

def main():
    enrich=read('gene_age_ir_enrichment');main=enrich[enrich.cohort=='protein_coding'].set_index('broad_age_class').loc[CLASSES].reset_index()
    all_genes=enrich[enrich.cohort=='all_age_annotated'].set_index('broad_age_class').loc[CLASSES].reset_index()
    regress=read('gene_age_regression');sens=read('sensitivity_summary');lengths=read('gene_length_by_age');lengthtests=read('gene_length_confounding_tests');trend=read('overall_age_trend')
    maps=pd.read_csv(EXP/'results/mapping_summary_by_age.tsv',sep='\t');audit=read('mapping_audit');genes=read('gene_level_ir_overlap')
    meta=json.loads((EXP/'metadata/mapping_summary.json').read_text());meta['current_mapped_biotype_counts']=genes.gene_biotype.value_counts().to_dict();meta['strict_protein_coding_definition']="RefSeq gene_biotype exactly 'protein_coding'. Other biotypes include immune-gene segments (V_segment/C_region/J_segment), not only noncoding genes. The all-mapped sensitivity restores these alongside lncRNAs/pseudogenes."
    (EXP/'metadata/mapping_summary.json').write_text(json.dumps(meta,indent=2)+'\n')
    # Make numerical underflow distinguishable from a truly absent result in
    # exported machine tables, without refitting or rerunning any shifts.
    for name in ['gene_age_regression','gene_length_confounding_tests']:
        x=read(name);x['p_value_report']=x.p_value.map(ptext);x.to_csv(EXP/f'results/{name}.tsv',sep='\t',index=False)
    plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
    x=np.arange(6);ticks=['Ancient /\ncellular','Eukaryote','Metazoan','Vertebrate','Mammal','Primate'];colors=['#416B96']*5+['#C27437']
    main.to_csv(EXP/'plots/gene_age_ir_enrichment.source.tsv',sep='\t',index=False)
    fig,ax=plt.subplots(figsize=(9.3,5.1));ax.axhline(1,color='#8A8A8A',lw=1,ls='--',zorder=0)
    ax.scatter(x-.11,main.observed_expected_ratio,c=colors,s=60,zorder=4,label='Observed / expected')
    ax.scatter(x+.11,np.ones(6),s=22,c='#C8C8C8',zorder=2,label='Shifted-null reference')
    ax.vlines(x+.11,main.null_relative_q025,main.null_relative_q975,color='#666666',lw=1.4,zorder=3)
    for col in ['null_relative_q025','null_relative_q975']:ax.hlines(main[col],x+.06,x+.16,color='#666666',lw=1.4,zorder=3)
    for i,r in main.iterrows():ax.annotate(f'{r.observed_expected_ratio:.2f}×',(i-.11,r.observed_expected_ratio),xytext=(0,-18 if r.observed_expected_ratio<1 else 10),textcoords='offset points',ha='center',fontsize=10)
    ymax=max(main.observed_expected_ratio.max(),main.null_relative_q975.max())*1.3
    ax.set(xticks=x,xticklabels=ticks,xlim=(-.5,5.5),ylim=(0,ymax),ylabel='IR-arm bp observed / expected',xlabel='Gene age class (oldest → youngest)',title='Protein-coding genes in CHM13v2');ax.legend(loc='upper left',fontsize=10)
    fig.text(.5,.015,'Grey intervals: central 95% of 1,000 whole-mask shifts / null mean.\nColored points: fixed observed / null mean; no observed-overlap error bars.',ha='center',fontsize=9,linespacing=1.4)
    fig.tight_layout(rect=(0,.09,1,1));save(fig,'gene_age_ir_enrichment')
    main[['broad_age_class','n_genes','genes_with_any_IR_overlap','fraction_genes_with_any_IR_overlap']].to_csv(EXP/'plots/gene_age_gene_overlap.source.tsv',sep='\t',index=False)
    fig,ax=plt.subplots(figsize=(9.3,4.9));ax.bar(x,main.fraction_genes_with_any_IR_overlap,color=colors,width=.62)
    for i,r in main.iterrows():ax.text(i,r.fraction_genes_with_any_IR_overlap+.015,f'{100*r.fraction_genes_with_any_IR_overlap:.1f}%\nn={int(r.n_genes):,}',ha='center',va='bottom',fontsize=9)
    ax.set(xticks=x,xticklabels=ticks,ylim=(0,max(.65,main.fraction_genes_with_any_IR_overlap.max()*1.27)),ylabel='Fraction of genes overlapping an IR arm',xlabel='Gene age class (oldest → youngest)',title='Observed gene-body overlap (≥1 bp)');ax.yaxis.set_major_formatter(PercentFormatter(1))
    fig.text(.5,.015,'Unique mapped genes with RefSeq gene_biotype = protein_coding. Bars are observed fractions; no error bars.',ha='center',fontsize=9)
    fig.tight_layout(rect=(0,.065,1,1));save(fig,'gene_age_gene_overlap')

    row=regress[(regress.cohort=='protein_coding')&(regress.threshold=='has_ir_overlap')&(regress.model=='age_length_adjusted')&(regress.term=='ordered_age_index')].iloc[0]
    unadjusted=regress[(regress.cohort=='protein_coding')&(regress.threshold=='has_ir_overlap')&(regress.model=='age_only')&(regress.term=='ordered_age_index')].iloc[0]
    linear=sens[(sens.cohort=='protein_coding')&(sens.threshold=='has_ir_overlap')].iloc[0]
    categorical=regress[(regress.cohort=='protein_coding')&(regress.threshold=='has_ir_overlap')&(regress.model=='categorical_age_length_adjusted')&(regress.term.isin(CLASSES[1:]))].copy();categorical['P']=categorical.p_value.map(ptext)
    primate=main[main.broad_age_class=='primate'].iloc[0];primate_map=maps[maps.broad_age_class=='primate'].iloc[0];mammal=main[main.broad_age_class=='mammal'].iloc[0]
    comparison=[]
    prior={'ancient':'~0.43','eukaryote':'~0.5-range','metazoan':'~0.5-range','vertebrate':'~0.46','mammal':'1.22; enrichment P≈0.02','primate':'not supplied (new extension)'}
    for r in main.itertuples():comparison.append(dict(broad_age_class=r.broad_age_class,professor_reported=prior[r.broad_age_class],current_observed_expected=f'{r.observed_expected_ratio:.3f}',current_direction='enriched' if r.observed_expected_ratio>1 else 'depleted',empirical_P=ptext(r.empirical_p_two_sided)))
    comparison=pd.DataFrame(comparison);comparison.to_csv(EXP/'results/claimed_result_audit.tsv',sep='\t',index=False)
    reproduction=pd.DataFrame([dict(item=k,previous_analysis_status='not recovered',current_analysis=v)for k,v in [('gene-age source','Single author-distributed Stein–Hoshen 2021 human supplementary table, derived from Litman–Stein consensus ages'),('original identifiers','Source workbook provides HGNC symbols; bridge to NCBI Gene/HGNC identifiers through the downloaded HGNC snapshot'),('age bins','Six broad classes frozen before overlaps; detailed source strata retained'),('gene coordinates','Existing RefSeq CHM13v2 GFF, same coordinate conversion as current project genic enrichment'),('expected overlap','1000 complete-mask circular shifts, one chromosome offset per iteration'),('overall trend test','Spearman across six O/E values, tested against the same spatial null; not the unknown old test'),('length-adjusted model','Binomial logistic, broad ordinal age index 0–5 plus log10 gene-body length; prior age-step coding unknown')]])
    reproduction.to_csv(EXP/'metadata/reproduction_audit.tsv',sep='\t',index=False)
    cohort_comparison=main[['broad_age_class','observed_expected_ratio']].rename(columns={'observed_expected_ratio':'protein_coding_OE'}).merge(all_genes[['broad_age_class','observed_expected_ratio']],on='broad_age_class').rename(columns={'observed_expected_ratio':'all_mapped_OE'})
    methods=genes.mapping_method.value_counts().rename_axis('mapping_method').reset_index(name='unique_genes')
    primate_status=audit[audit.broad_age_class=='primate'].status.value_counts().to_dict()
    cohort_sens=sens.copy()
    for p in ['unadjusted_p_value','length_adjusted_p_value']:cohort_sens[p]=cohort_sens[p].map(ptext)
    bp_table=main.copy()
    for p in ['total_gene_body_bp','merged_gene_body_bp','observed_IR_overlap_bp','null_mean_bp','null_q025_bp','null_q975_bp']:bp_table[p+'_Mb']=bp_table[p]/1e6
    bp_table['P']=bp_table.empirical_p_two_sided.map(ptext);bp_table['BH']=bp_table.p_BH_six_age_classes.map(ptext)
    trend_main=trend[trend.cohort=='protein_coding'].iloc[0];confound=lengthtests[(lengthtests.cohort=='protein_coding')&lengthtests.test.str.startswith('Spearman')].iloc[0]
    primary_lengths=lengths[lengths.cohort=='protein_coding']
    report=f'''# Gene age and long-IR association in CHM13v2

Completed locally on {datetime.now(timezone.utc).isoformat()}. All new files are confined to `experiments/gene_age_ir_enrichment_20261104/`. Existing IR outputs and RefSeq annotation were read without modification. No DW-IRF rerun and no `figures/data/` writes.

## Findings

The independent audit supports **strong depletion of IR-arm bp in ancient genes**, and identifies **primate-specific enrichment**. It does **not** reproduce the supplied mammal-specific bp enrichment: the six frozen protein-coding age classes give O/E ratios **{', '.join(f'{x:.3f}' for x in main.observed_expected_ratio)}**, oldest to youngest. Mammal-specific genes are depleted at {mammal.observed_expected_ratio:.3f}×, whereas primate-specific genes are enriched at {primate.observed_expected_ratio:.3f}×. These mammal and primate classes are mutually exclusive.

The requested length-adjusted ordered model gives **OR={row.odds_ratio:.3f} per younger broad age step** (95% CI {row.ci95_low:.3f}–{row.ci95_high:.3f}, P={ptext(row.p_value)}). However, a categorical age model fits much better (likelihood-ratio P={ptext(linear.categorical_vs_ordered_p)}). Thus the single age-step OR is a requested summary of a **strongly nonlinear** age association, not evidence of a smooth monotonic increase across every class. The bp O/E trend is not significant under the spatial null (Spearman ρ={trend_main.rho:.3f}, two-sided empirical P={trend_main.empirical_p_two_sided:.3f}).

## Reproduction audit

**The exact Claude analysis was not recoverable.** Repository-wide file-name and code/note searches, plus 1,659 tabular headers, found no gene-age data or analysis script. The only substantive repository hit was the gene-age task note in `README.md`. Searches also covered the supplied numerical claims; matching numbers elsewhere concerned unrelated analyses. Search records are retained under `metadata/prior_*`.

The previous age source, IDs, grouping rules, coordinate version, expectation formula, overall trend test and exact regression coding remain unknown. The current CHM13 genic-analysis code and mask *were* recovered, and are reused here. This is a published-source **independent audit and primate extension**, not an exact methodological reproduction. Differences cannot be assigned to any one undocumented historical choice.

{table(comparison,{'broad_age_class':'Age class','professor_reported':'Professor’s approximate claim','current_observed_expected':'Current O/E','current_direction':'Current direction','empirical_P':'Two-sided shift P'})}

The ancient value is close to the supplied ~0.43; the eukaryote/metazoan/vertebrate values are lower than the supplied ~0.5-range. Mammal enrichment at 1.22 and its P≈0.02 are not reproduced. The reported overall trend P≈0.026 is not reproduced by the newly specified spatial-null trend test. The OR direction agrees with a younger-age association after length adjustment, but **1.240 is not a numerical reproduction of 1.12**, and the old definition of an age step is unknown.

## Source, identifiers and frozen age classes

The single gene-age resource is the author-distributed human workbook **`TABLE S2_HUMAN full PIVOT.xlsx`**, sheet **`FULL DATA with pivot`**, columns A–C, from [Stein & Hoshen (2021), BMC Genomics 22:794](https://doi.org/10.1186/s12864-021-08066-3). It distributes the consensus-style ages developed by [Litman & Stein (2019), Seminars in Oncology 46:3–9](https://doi.org/10.1053/j.seminoncol.2018.11.002). We use the supplied modal-value column and do not combine age resources or infer new ages. The directly accessible 2021 author supplement is used, not an unverified reconstruction of the inaccessible original 2019 supplementary table.

The workbook contains **{meta['total_source_rows']:,} symbol rows**, **{meta['age_annotated_rows']:,} valid ages**, and **{meta['missing_age_rows']} missing ages**. Five legitimate ages stored as text were parsed numerically. The 2021 paper mentions 19,781 genes; the actual worksheet has 19,780 data rows, and we use the observed contents without manufacturing an extra assignment. Numeric subdivision labels (15.1/15.2 and 19.1/19.2), original cell values and historical chromosomes are preserved in `data/gene_age_source.tsv`.

The source supplies gene symbols, not stable numerical IDs. We bridge case-normalized symbols through the [HGNC complete set](https://www.genenames.org/download/archive/), last modified 2026-10-30, using approved symbols, then previous symbols, then unambiguous aliases. Annotation lookup prioritizes **NCBI Gene ID**, then HGNC cross-reference; a symbol-only RefSeq fallback is used only without an authoritative stable-ID mapping. Ambiguous matches and one-to-many loci are excluded. Exact inputs, URLs, byte sizes, versions and SHA256 hashes are in `metadata/source_manifest.tsv`; the intact workbook and HGNC snapshot are retained.

Mapping outcomes for {meta['total_source_rows']:,} source rows:

{table(pd.DataFrame(list(meta['mapping_status_counts'].items()),columns=['status','rows']),{'status':'Outcome','rows':'Source rows'})}

After rejecting conflicting ages for **{meta['target_genes_with_conflicting_ages']} target genes** and collapsing **{meta['target_genes_with_equivalent_source_aliases']} equivalent same-age alias pairs**, there are **{meta['unique_mapped_genes']:,} unique mapped genes**, of which **{meta['protein_coding_mapped_genes']:,}** have current RefSeq `gene_biotype=protein_coding`. Source duplicate symbols: {meta['source_duplicate_symbols']}; duplicate-symbol names in the in-scope annotation: {meta['annotation_duplicate_symbol_names']}; annotation NCBI IDs occurring at multiple loci: {meta['annotation_multiple_loci_NCBI_IDs']}. No arbitrary locus was selected from these ambiguous cases. Per-source decisions are in `results/mapping_audit.tsv`.

{table(methods,{'mapping_method':'Mapping route','unique_genes':'Unique target genes'})}

Source-to-target mapping by age:

{table(maps,{'broad_age_class':'Age','source_assigned_genes':'Source ages','source_rows_mapped_unique':'Mapped source rows','unique_target_genes':'Unique targets','protein_coding_target_genes':'Protein-coding targets','mapping_rate':'Mapping fraction','unmapped_or_excluded':'Unmapped/excluded'})}

The primary protein-coding definition is **literally the RefSeq `protein_coding` biotype**. The remaining {meta['non_protein_coding_mapped_genes']} mapped genes include immune-gene segments as well as lncRNAs and pseudogenes, so they should not all be described as functionally noncoding. Their exact biotype counts are in `metadata/mapping_summary.json`. The all-mapped sensitivity restores them. Because this source workbook lists originally protein-coding genes, that sensitivity is **not** a comprehensive analysis of all noncoding human gene ages.

`data/age_class_mapping.tsv` was frozen before any overlap calculation; its timestamp and hash are in `metadata/age_mapping_freeze.json`. Broad bins, ordered oldest→youngest with indices 0–5, are: source 1 ancient; 2–4 pre-animal eukaryotes; 5–10 metazoans before Craniata; 11–14 vertebrates before Mammalia; 15–18 mammals before Primates; and 19 plus its subdivisions primates. Holozoa is pre-metazoan. Euarchontoglires remains in the mammal group. Broad primate membership includes monkey/great-ape sub-strata; it does not assert that every such gene arose at the primate ancestor. Fine source labels remain unchanged.

## Coordinates, IR mask and primary bp analysis

Gene bodies come from the existing **`GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz`** annotation. GFF coordinates convert to BED `[start−1,end)`, matching the current project's genic enrichment script. The analysis includes **chr1–chr22, chrX and chrY**, matching that analysis; mitochondrial genes are outside this domain. Historical source-workbook coordinates/chromosomes are not used to replace RefSeq coordinates or force a mapping.

The existing September production merged arm mask is reused verbatim: **78,146 intervals, 474,577,610 bp**, derived from containment-filtered calls with arms ≥1 kb. Spacers are excluded. No catalogue reconstruction was performed. Within each age class and cohort, overlapping gene bodies are merged separately on each chromosome for the primary bp statistic. Thus both the IR and gene masks avoid within-class double counting. Summed gene lengths and per-gene overlap totals are also retained; genes of different ages can overlap, so class totals are not disjoint genome partitions.

Primary protein-coding results (Mb = 1,000,000 bp):

{table(bp_table,{'broad_age_class':'Age','n_genes':'Genes','total_gene_body_bp_Mb':'Summed body Mb','merged_gene_body_bp_Mb':'Merged body Mb','observed_IR_overlap_bp_Mb':'Observed IR Mb','null_mean_bp_Mb':'Expected IR Mb','observed_expected_ratio':'O/E','P':'Empirical P','BH':'BH q'})}

Full shifted-overlap intervals:

{table(bp_table,{'broad_age_class':'Age','null_median_bp':'Null median bp','null_q025_bp':'Null 2.5% bp','null_q975_bp':'Null 97.5% bp','fraction_gene_bp_in_IR':'Merged gene-bp IR fraction'})}

The null uses **1,000 independent whole-mask chromosome-wise circular shifts**, seed {SEED}. Genes and age labels stay fixed. Each chromosome gets one uniform integer offset per iteration; the *complete merged arm mask* rotates together and coverage is preserved exactly, including origin wrapping. Identical offsets are used across classes/cohorts, preserving their shared spatial dependence. Efficient periodic interval-prefix integration is mathematically equivalent to shifting the mask, and was checked against explicit wrapped-mask intersections.

Empirical P is two-sided doubled-minimum-tail with +1 correction, with both one-sided tails also saved. BH correction covers the six age tests within each cohort. The minimum possible two-sided value is 2/1001≈0.001998; this is Monte Carlo resolution, not an exact smaller tail probability. Expected overlap is the mean shifted overlap. The full central 95% null distribution interval, separate Monte Carlo CI of its mean, and an inverted-null-denominator ratio range are saved. The latter is **not a sampling CI for the fixed observed overlap**. The primary figure shows fixed observed ratios alongside normalized null intervals centered around expected ratio 1, with no invented observed-overlap error bars.

## Explicit primate extension

The source contains **{int(primate_map.source_assigned_genes)} primate-age genes**; **{int(primate_map.unique_target_genes)} map uniquely ({100*primate_map.mapping_rate:.1f}%)**, and **{int(primate.n_genes)}** are current RefSeq protein-coding genes. Primate mapping outcomes: `{primate_status}`.

For these protein-coding genes, summed gene-body length is **{int(primate.total_gene_body_bp):,} bp**, merged body length **{int(primate.merged_gene_body_bp):,} bp**, observed IR-arm overlap **{int(primate.observed_IR_overlap_bp):,} bp**, and expected overlap **{primate.null_mean_bp:,.1f} bp** (full null interval {primate.null_q025_bp:,.1f}–{primate.null_q975_bp:,.1f} bp). O/E is **{primate.observed_expected_ratio:.3f}**, two-sided empirical P={primate.empirical_p_two_sided:.6f}, BH q={primate.p_BH_six_age_classes:.6f}. **{int(primate.genes_with_any_IR_overlap)}/{int(primate.n_genes)} ({100*primate.fraction_genes_with_any_IR_overlap:.2f}%)** have ≥1 bp arm overlap. This contrasts with mammal-before-primate genes at {mammal.observed_expected_ratio:.3f}× expected bp and {100*mammal.fraction_genes_with_any_IR_overlap:.2f}% gene overlap; a monotonic continuation across all ages is not assumed.

## Length adjustment and nonlinearity

Each gene is one observational unit. The primary response is ≥1 bp positive arm overlap; sensitivity responses are ≥100 bp and ≥1% of body length. The requested model is `has_ir_overlap ~ ordered_age_index + log10(gene_length_bp)`. Age steps are broad ordinal categories, not equal intervals of evolutionary time.

The age-only model gives OR **{unadjusted.odds_ratio:.3f}** (95% CI {unadjusted.ci95_low:.3f}–{unadjusted.ci95_high:.3f}, P={ptext(unadjusted.p_value)}). After length adjustment, the age coefficient is **{row.coefficient:.6f}**, OR **{row.odds_ratio:.3f}**, 95% CI **{row.ci95_low:.3f}–{row.ci95_high:.3f}**, P={ptext(row.p_value)}. This distinction matters: the raw fraction of IR-positive genes does not increase smoothly across ages.

Length differs strongly by age (Spearman age index versus log10 length ρ={confound.statistic:.3f}, P={ptext(confound.p_value)}). Protein-coding length distributions:

{table(primary_lengths,{'broad_age_class':'Age','n_genes':'Genes','median_bp':'Median bp','q25_bp':'Q1 bp','q75_bp':'Q3 bp','q05_bp':'5% bp','q95_bp':'95% bp'})}

Replacing the ordinal age term with a categorical term improves the length-adjusted model by LR={linear.categorical_vs_ordered_LR:.3f}, df={int(linear.categorical_vs_ordered_df)}, P={ptext(linear.categorical_vs_ordered_p)}. Therefore the ordered slope should not stand alone. Categorical odds relative to ancient genes, conditional on the same log-length model, are:

{table(categorical,{'term':'Age versus ancient','odds_ratio':'OR','ci95_low':'95% CI low','ci95_high':'95% CI high','P':'Pointwise P'})}

**The two estimands differ:** bp O/E compares gene-body sequence with a spatial expectation, whereas the regression compares the chance of *any* overlap between genes conditional on length. Mammal-specific genes can therefore be bp-depleted yet have higher length-adjusted binary odds than ancient genes. This is not a contradiction and should not be presented as mammal bp enrichment.

## Requested sensitivities

{table(cohort_comparison,{'broad_age_class':'Age','protein_coding_OE':'Protein-coding bp O/E','all_mapped_OE':'All mapped bp O/E'})}

{table(cohort_sens,{'cohort':'Cohort','threshold':'Gene-overlap threshold','n_genes':'Genes','positive_genes':'IR-positive','unadjusted_odds_ratio':'Age-only OR','length_adjusted_odds_ratio':'Length-adjusted OR','length_adjusted_ci95_low':'95% CI low','length_adjusted_ci95_high':'95% CI high','length_adjusted_p_value':'Adjusted-model P'})}

The qualitative bp result is stable across strict protein-coding and all mapped current biotypes: older and mammal-before-primate classes are depleted, while the primate class is enriched. The ordered length-adjusted OR is also similar under the two overlap sensitivities, but this does not repair its strong age nonlinearity. Age-specific gene-positive fractions for all thresholds/cohorts are in `results/gene_age_binary_sensitivity.tsv`. These sensitivity P values are descriptive correlated checks, not independent replications.

## Caveats and validation

- Source ages are operational ortholog-consensus assignments with homology-detection, duplication and lineage-sampling uncertainty. They are not direct measurements of when a particular modern gene copy was born. The fine age labels and the single chosen resource were not changed to recover the target numbers.
- Mapping from historical symbols loses some genes and excludes ambiguous loci/conflicting ages. Current HGNC and RefSeq annotations differ from the original source. Primate mapping retention and biotype filtering are reported explicitly; no missing gene was treated as an IR-negative observation.
- Younger genes are shorter. The requested log-length adjustment substantially changes the ordered association; it does not account for every difference in gene families, expression or local genomic context.
- Overlapping and paralogous genes remain dependent. Within-class bp unions prevent base double counting and shared chromosome-wise null shifts preserve genomic structure, but model-based logistic CIs/P values assume independent gene observations and may overstate precision when loci/families cluster.
- Whole-chromosome positional shifts preserve coverage and local mask architecture but do not match local GC content, SDs, repeats or gene density. **Positional association does not show that IRs caused gene birth.** No causal or mechanistic claim follows from these results.

Every mapped gene's observed overlap was independently checked by direct intersections. Five selected null iterations were checked against explicitly wrapped masks (1,440 class/chromosome comparisons) with exact coverage preservation. Frozen age-map hashes and the production mask total were validated. Methods and software versions are in `metadata/parameters.json`; validation is in `metadata/analysis_validation.json`. File protection is checked separately in `metadata/protected_files_validation.json`.

Figures: `plots/gene_age_ir_enrichment.pdf` and `plots/gene_age_gene_overlap.pdf`, with PNG equivalents and source TSVs. Full per-gene IDs/ages/lengths/overlaps are in `results/gene_level_ir_overlap.tsv`. **The requested gene-age analysis is complete; no further exploratory analyses or paper-data packaging are initiated.**
'''
    (EXP/'REPORT.md').write_text(report)
    (EXP/'README.md').write_text('''# Gene age and IR enrichment

All work is local and confined to this experiment. Read [REPORT.md](REPORT.md) for the independent audit, primate-specific extension, confidence/null intervals, mapping losses, regression and limitations. No original Claude method/data was found, so this is not labeled an exact reproduction.

## Inputs and outputs

The single author-distributed gene-age source and HGNC identifier bridge are retained in `data/`; input paths, URLs, versions and SHA256 hashes are in `metadata/source_manifest.tsv`. Gene coordinates and production merged IR arms are reused read-only from the repository. Chromosomes 1–22/X/Y are included. `data/age_class_mapping.tsv` was frozen before overlap analysis. Primary gene bodies have RefSeq `gene_biotype=protein_coding`; an all-mapped sensitivity includes other biotypes, including immune gene segments.

Primary output tables: `results/gene_age_ir_enrichment.tsv`, `results/gene_level_ir_overlap.tsv`, `results/gene_age_regression.tsv`, `results/sensitivity_summary.tsv`, `results/mapping_audit.tsv`. Two PDF/PNG figures and their source tables are in `plots/`. Null overlaps and chromosome offsets are retained compactly in `data/circular_shift_null.npz`.

## Reproduce

Use `tools/repeat_finder_analysis_env/bin/python -B` for scientific analysis with numpy/pandas/scipy/statsmodels/matplotlib. Use the bundled Python listed in `metadata/source_extraction.json` for read-only openpyxl workbook extraction. Set `PYTHONDONTWRITEBYTECODE=1`; `settings.py` confines caches to this experiment.

1. `scripts/audit.py snapshot` captures the pre-existing file inventory and paper-data hashes; never reset the baseline.
2. `scripts/download_sources.py` downloads/reuses only the publisher supplement and HGNC bridge. Preserve the retained HGNC snapshot for exact reproducibility: the current-release URL can change, so compare checksums before replacing it.
3. With bundled Python, run `scripts/extract_source.py` to extract source A:C into `data/gene_age_source.tsv` without changing the workbook.
4. Run `scripts/prepare.py` to freeze the age map and audit identifier mapping. It cannot silently change an existing frozen mapping.
5. Run `scripts/analyze.py` for overlaps, 1,000 complete-mask circular shifts, binary sensitivities and logistic regressions.
6. Run `scripts/plot_report.py` for figures and report; run `scripts/validate.py` for independent exported-output checks, then `scripts/audit.py verify` for file protection.

No DW-IRF rerun, no TACC job, and no `figures/data/` changes are needed. The earlier Sniffles/VAF experiment remains stopped and unchanged.
''')
    print('Wrote both scientific figures, REPORT.md and README.md',flush=True)
if __name__=='__main__':main()
