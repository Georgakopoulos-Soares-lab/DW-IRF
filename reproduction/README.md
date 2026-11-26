# Manuscript reproduction

Start with the [reproduction guide](../docs/reproduction.md). The figure builds use the processed inputs that accompany the plotting code. Raw-input workflows use the original study subpaths and separately staged data.

| Figure | Processed sources | Analysis and plot entry points |
| --- | --- | --- |
| 1. Method and validation | `paper_data/{benchmark,validation,curated_chry}/data` and author artwork | ChrY benchmark, synthetic controls and curated Y/P1 studies in `experiments/`. Main panels from the figure build and retained plot notebooks. |
| 2. Human IR landscape | `paper_data/{ir_coverage,ir_catalog,ir_context,mirror_repeats}/data` | Human catalogue collectors and coverage, repeat context, and mirror completion studies. Main notebook and `publication_figures/main.py` sources. |
| 3. Somatic variants | `paper_data/{tcga_snv,tcga_cna,tcga_sv}/data` and `experiments/fig3_source_data_20261106/share` | TCGA SNV, CNA, SV, breakpoint categories and patient-block interval studies. Main build uses processed rates, enrichment, retained CIs and orientation summaries. |
| 4. Germline variants | `paper_data/{hprc_snv,hprc_inversions,paired_ir_geometry}/data` | HPRC2 SNV and PAV workflows, paired geometry preparation and breakpoint robustness. Main build uses the retained notebooks. |
| 5. Comparative apes | `paper_data/{primate_comparison,primate_case_study,primate_longest_ir}/data` and author artwork | Primate comparative sweep, copy-level orthology and case-study scripts. Main artwork preserves the original 5A/5B crops. Quantitative tables and editable chart sources are in the three bundles. |
| S1. Repeat enrichment and substrates | `supplementary_figures/source_data/S1*.tsv` | RepeatMasker circular-shift and substrate-geometry studies. |
| S2. L1 architecture | `supplementary_figures/source_data/S2*.tsv` | TE subfamily age and L1 architecture follow-up. Unplotted adjustment stages and full contribution data are retained. |
| S3. Alu architecture | `supplementary_figures/source_data/S3*.tsv` | Alu ascertainment and validation in the TE architecture follow-up. |
| S4. Gene age and conservation | `supplementary_figures/source_data/S4*.tsv` | Gene-age enrichment and native hg38 phyloP studies. The plotted conservation contrast uses IR arms and spacers within the same-gene subset. |
| S5. Ape coverage and length distributions | `supplementary_figures/source_data/S5*.tsv` and the chromosome-panel vectors | Primate comparative sweep and distribution summaries. Plot layout retains the published chromosome-panel order. |

Use [the panel build](figure_corrections/README.md) for the five main figures and [the supplementary build](supplementary_figures/README.md) for S1–S5. Use [the plotter](paper_data/README.md) for all 16 individual analysis bundles.

The [manuscript evidence index](manuscript/claim_evidence.tsv) records the analysis scope by topic. Use its evidence IDs to locate retained files and authorized inputs in the [source availability table](manuscript/evidence_availability.tsv). Raw analysis dependencies are listed in the [analysis index](experiments/README.md).
