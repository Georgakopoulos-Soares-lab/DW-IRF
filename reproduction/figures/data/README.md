# Analysis source bundles

This directory is the compact, paper-facing record of completed analyses. Each bundle has a summary, processed inputs in `data/`, and plotting code. The scripts generate PDF and 300-dpi PNG outputs in `plots/`.

The [source manifest](source_manifest.tsv) links all 16 bundles to retained analysis code or catalogue documentation. Its paths are relative to `reproduction/`.

## Analyses

**`primate_case_study`**

Top five inversion-associated primate IR case studies: C022, C034, C187, C173,
and C004. Includes aggregate human support, six-species architecture and orthology evidence, and five reproducible case-study figure sets. Sequence evidence and exact cohort breakpoint coordinates are external inputs. Observed architecture is
distinguished from evolutionary hypotheses.

**`benchmark`**  
chrY runtime, memory, and parallel scaling of original IRF versus DW-IRF. Original-IRF 350 and 400 kb points are treated as 24-hour timeouts.

**`validation`**  
Synthetic truth-set recovery for original IRF and DW-IRF, plus the orientation-resolved chrY P1 audit. Establishes sensitivity and documents why unconstrained sequence identity is not sufficient IR validation.

**`curated_chry`**  
Per-locus recovery of the 12 curated CHM13v2 chrY palindromes/IRs, plus conclusive IR-versus-DR support for the P1 locus across HPRC Release 2 male chrY assemblies. Reports raw and retained DW-IRF match counts plus mean left/right arm-union recovery.

**`ir_catalog`**  
Chromosome-level call counts and arm/spacer geometry for the completed CHM13v2 DW-IRF catalogue. These are descriptive call summaries and include overlapping calls.

**`ir_coverage`**  
Genome, chromosome, and 1-Mb position-bin IR-arm coverage for hg38 and T2T-CHM13v2, including centromeres, mirror-repeat arm coverage, and the T2T spacer-at-least-1-kb sensitivity analysis.

**`ir_context`**  
T2T IR-arm enrichment in gene bodies, exons, introns, intergenic sequence, and RepeatMasker regions, plus substrate geometry. Positional tests use 1,000 chromosome-wise circular shifts; detailed RepeatMasker class/family plots are omitted.

**`tcga_snv`**  
Somatic mutation density in hg38 IR arms by cancer and tissue, with patient-bootstrap 95% confidence intervals. This is coverage-based descriptive enrichment and does not use a covariate-matched mutation null.

**`tcga_cna`**  
Breakpoint, same-IR pairing, homologous-offset, and boundary-distance analyses for TCGA CNAs. Comparison panels show blue observed bars and orange null-mean bars, with null reference intervals only. Full distributions of all 1,000 circular shifts are plotted separately. Patient-bootstrap CIs appear on enrichment ratios only. The superseded interval-overlap-only analysis is excluded.

`primate_longest_ir/` compares each species’ longest retained IR against all seven genomes. It provides separate sequence-distribution and inferred-neighbourhood matrices, seven source-specific chromosome distribution plots, and a native architecture overview. Homology, broad flank inference, terminal anchor hints, and unresolved states are distinguished explicitly.

**`tcga_sv`**  
Tumor-weighted breakpoint geometry for 6,636 BEDPE callsets from 5,387 available tumors. Uses 1,000 callset/chromosome circular shifts; the IR-pairing null was skipped.

**`hprc_snv`**  
Individual-weighted germline SNV enrichment in CHM13v2 IR arms for 230 HPRC2 individuals. Observed values are fixed point statistics without reported CIs. Uses sample callable regions and 1,000 chromosome-wise arm-mask shifts with explicit null reference intervals; unavailable observed intervals are NA, never zero.

**`hprc_inversions`**  
Authoritative PAV inversion-boundary enrichment for 231 HPRC2 individuals, with size bins and homologous positions. Retains cohort summaries, uncertainty, validation and sparse-null diagnostics. Event, mapping and participant tables are protected research inputs.

**`paired_ir_geometry`**  
Arm and spacer geometry of unique same-IR pairs linked to HPRC PAV inversions or TCGA inversion-compatible `++/--` BNDs. The comparison is descriptive because the cohorts use different assemblies, catalogues, and variant ascertainment.

The main CNA, TCGA SV, and HPRC inversion breakpoint panels share these categories: **Any IR, any arm**; **Both breakpoints in arms, no same-IR pair**; **Same IR, opposite arms**. The latter two are disjoint and sum to inclusive both-arm overlap; any-arm includes both. A valid opposite-arm match to any one IR excludes an event from the middle category. All three bundles publish 1,000 matched circular-null iterations and new `breakpoint_category_enrichment` figures with block-bootstrap 95% CIs (patient, tumor, or individual blocks, respectively). Null intervals describe the circular distribution; enrichment CIs are conditional on its fixed mean. Observed percentages have no error bars.

**`mirror_repeats`**  
CHM13v2 mirror-repeat arm coverage and arm/spacer geometry for the completed, D-grid-certified long-repeat sweep. This is descriptive; direct and everted repeats are not part of the bundle.

## Plotting

Install the [optional plotting dependencies](../../../docs/reproduction.md#figures-from-processed-data), then run:

```bash
python reproduction/figures/data/plotter.py tcga_sv
```

Supporting plots read the processed data in their bundle. `environment.tsv` records a historical plotting environment. Use the pinned dependencies in the reproduction guide for the verified clean build. Shared styling is in `plot_common.py`; every script saves an editable PDF and a PNG at an explicit 300 DPI.

## Scope

The general HPRC merged-SV analysis is still incomplete and is therefore not represented as a result bundle; the authoritative PAV inversion analysis is complete. The direct-repeat survey remains unrun. Raw TCGA, HPRC, genome FASTA, and full IR-call datasets remain outside this directory.
