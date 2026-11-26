# DW-IRF supplementary figures

The vector masters and 600 dpi PNGs are in the chosen output directory under `figures/`. Figures S1–S4 are 180 mm wide and S5 is 6.5 × 9 inches. Standalone panel SVGs, PDFs and PNGs are in its `panels/` subdirectory. The combined PDF preserves the size of each master page. Captions are in `CAPTIONS.md`.

## Rebuild

From the repository root, with the Python dependencies in `docs/requirements-figures.txt` and Poppler's `pdftoppm` installed:

```sh
python reproduction/build_figures.py --set supplementary --output results/figures
```

The build reads the processed tables bundled here and uses the shared manuscript styling in `publication_figures/style.py`, `paper_data/plot_common.py` and `scripts/analysis/figure_style.py`. To re-extract the tables from the evidence bundle:

```sh
python reproduction/supplementary_figures/prepare_data.py /path/to/SUPPLEMENTARY_RESULTS_TABLES.zip --output results/reextracted_supplementary_tables
```

The selections in `prepare_data.py` identify the dossier members and estimators. S1A and S1B start with the original plotted-data TSVs from `experiments/paper_enrichment_analysis_20260909/results/`. S1B adds L2, Alu and ERVL from the observed and circular-shift RepeatMasker tables. S2B plots two of the four saved recent and older group comparisons. S2D plots the 5 kb cutoff from the full cumulative-contribution table. S5A embeds the archived chromosome-coverage vector master bundled under `assets/ape_chromosome_coverage.{pdf,svg}`. Its chromosome and whole-genome values are in `source_data/S5A.tsv` and `source_data/S5A_genome_totals.tsv`. S5B and S5C retain the approved heatmap color scaling and species order from `publication_figures/supplement.py`.

All four L1 adjustments, the corresponding contrasts and confidence intervals, and all L1 arm length cutoffs are in `source_data/S2B.tsv`, `source_data/S2_l1_copy_adjustment_contrasts.tsv` and `source_data/S2_l1_cumulative_contribution.tsv`. The gene-age odds ratios and confidence intervals are in `source_data/S4_gene_age_adjusted_odds.tsv`. The conservation source `source_data/S4C.tsv` includes paired differences and gene-block bootstrap intervals.
