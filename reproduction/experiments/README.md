# Manuscript analysis sources

These are historical analysis sources. The processed figure build uses the separately retained [figure data](../figures/README.md). Study paths are preserved for provenance. See the [reproduction guide](../../docs/reproduction.md) for data sources and workflow order.

| Analysis | Source |
| --- | --- |
| Runtime and synthetic validation | [ChrY benchmark](chry_irf_dwirf_benchmark_linear_20260721/run_benchmark.py), [synthetic validation](synthetic_irf_dwirf_validation_20260909/run_synthetic_validation.py) |
| Curated Y and P1 | [CHM13 curated recovery](t2t-chrY_curated_IR_detection), [GRCh38 proxy recovery](hg38-chrY_curated_IR_detection), [P1 evidence](chry_p1_lit_validation) and [haplotypes](p1_hprc_all_haplotypes) |
| Human coverage and repeat-type controls | [GRCh38 sweep](hg38_full_genome_sweep_vista_20260730), [reference coverage comparison](hg38_t2t_ir_coverage_comparison_20260831), [minimum-spacer control](t2t_ir_arm_coverage_spacer_ge1kb_20260909), [mirror sweeps](t2t_non_inverted_repeat_sweeps_20260831) and [completion audit](mirror_sweep_completeness_audit_20261107) |
| Genomic context and repeat composition | [Context plot source](paper_enrichment_analysis_20260909), [substrate geometry](ir_substrate_geometry_20260726), [subfamily age](te_subfamily_age_ir_20261115), [L1 and Alu analyses](te_architecture_followup_20261123) |
| Somatic variants and breakpoints | [SNV](tcga_ir_repeat_enrichment_20260723), [CNA](tcga_cna_breakpoint_ir_enrichment_hg38_20260828), [SV](tcga_sv_ir_enrichment_hg38_20260910), [shared breakpoint categories](breakpoint_categories_20261018), [intervals](paper_intervals_20261017) |
| Germline variants | [HPRC SNV](hprc_r2_snv_ir_enrichment_chm13v2_20260912), [PAV inversions](hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912), [broad inversion analysis](hprc_r2_pav_inversion_ir_broad_20261010), [inversion frequency sensitivity](hprc_inversion_frequency_by_ir_20261104), [paired IR geometry](../figures/data/paired_ir_geometry/prepare_data.py) |
| Comparative primates | [Catalogue sweeps](t2t_primate_dwirf_comparison_20260913), [case-study validation](primate_sv_case_study_both_20261010), [copy-level orthology](primate_ir_architecture_orthology_20261114) |
| Gene age and conservation | [Gene-age analysis](gene_age_ir_enrichment_20261104/scripts/analyze.py), [original 17-way analysis](phylop_conservation/scripts/analyze.py) and [three-depth phyloP analysis](phylop_evolutionary_depth_20261115/scripts/summarize.py) |
| Sensitivity analyses | [Synthetic matching, SV quality, edge robustness, SEDEF and ape distributions](minimal_scientific_controls_20261108) |

The benchmark accepts `--fasta` and `--irf-binary`. Synthetic validation accepts `--human-fasta` and `--irf-binary`. Both describe the available modes with `--help`. The paired geometry entry point accepts `--hprc-mapping`, `--tcga-mapping` and `--out-dir`.

For case-study input assembly, set `DWIRF_CASE_SOURCE`, `DWIRF_HPRC_INVERSION_RESULTS` and `DWIRF_CASE_OUTPUT` to the authorized experiment, inversion results and output directories. Historic provenance tables use path markers such as `${DWIRF_WORK_ROOT}`. Replace them with the authorized file locations when preparing an executable job manifest.

For historical cluster scripts, supply the site account and partition as Slurm options and export paths for the inputs the script uses. Common variables include `DWIRF_REPO_ROOT`, `DWIRF_WORK_ROOT`, `DWIRF_SCRATCH_ROOT`, `DWIRF_SCRATCH_PARENT`, and `DWIRF_DATA_DIR`. The reusable core cluster tooling uses `DW_IRF_SCRATCH_ROOT`. Script-specific settings override the corresponding defaults.

The release candidate includes source and selected aggregate tables. Large run outputs, cohort-level inputs, and intermediate files must come from the original authorized environment or publication deposit.

The L1 sampling test fixture contains the eight fields used by the existing regression checks. The full reconstruction and alignment records are retained with the original analysis inputs.

Some historical preparation scripts depend on research-only intermediates or preceding scripts that are outside this checkout. The processed figure build and supporting plot bundles run from the retained inputs.
