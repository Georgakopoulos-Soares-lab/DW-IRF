# Publication reproduction

Build and test the detector using the [software README](../README.md). Use this guide to reproduce the figures and to locate the inputs for the underlying analyses.

## Figures from processed data

Use Python 3.13, Poppler's `pdftoppm`, and the dependencies below. Arial is used for selected panels when it is available. Keep the fonts and dependency versions fixed when comparing page layout.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r docs/requirements-figures.txt
python reproduction/figures/build.py
python reproduction/figures/data/plotter.py --list
python reproduction/figures/data/plotter.py --keep-going
```

The [figure index](../reproduction/figures/README.md) links all ten approved PDF masters, bundled inputs, and panel sources. The figure build reads the retained data and artwork crops from the checkout. It writes PDF, SVG, 600 dpi PNG, combined previews, and panel manifests under `results/figures/`. Use `--set supplementary` or `--set main` to build one set. The 16 supporting plot bundles write PDFs and PNGs into ignored `plots/` directories.

The [supplementary captions](../reproduction/figures/supplementary/CAPTIONS.md) describe the panel numbering and uncertainty intervals. Intermediate L1 adjustments, cumulative curves, gene-age odds ratios, and paired conservation differences are retained in the supplementary source tables.

## Recomputing analyses

Run historical study scripts from `reproduction/`. Set `DWIRF_DATA_DIR` for reference or cohort data when supported. For Slurm, set `DWIRF_REPO_ROOT` to the absolute path of `reproduction/`, `DWIRF_SOFTWARE_ROOT` to its parent, and select a site-specific account, partition, Python environment and scratch directory. The scripts preserve their historical study subpaths so cross-study inputs can be placed consistently. Some historical launchers require additional authorized inputs or stage-specific paths described in their source. Consult the [analysis index](../reproduction/experiments/README.md).

| Workflow | Required inputs and settings |
| --- | --- |
| Runtime, synthetic truth sets and curated Y | Native hs1 chrY and GRCh38 chr21 background. Run benchmarks with the official upstream IRF 3.09 binary. The [benchmark](../reproduction/experiments/chry_irf_dwirf_benchmark_linear_20260721/run_benchmark.py) and [synthetic validation](../reproduction/experiments/synthetic_irf_dwirf_validation_20260909/run_synthetic_validation.py) expose input flags. The historical P1 all-haplotype launcher also requires the original authorized manifests and precursor helpers. |
| Genome catalogues and mirror repeats | Start from matching native references. See the [catalogue guide](../reproduction/catalogues/README.md) and the deposit's per-assembly files for the D grid, score, arm threshold, suppression profile, provenance exceptions and coordinate conversions. |
| Arm coverage, context, substrate and TE analyses | Supply the native arm unions, chromosome sizes, RefSeq annotation, RepeatMasker, CenSat and segmental duplications. The context null uses 1,000 chromosome-wise circular shifts with seed 1. TE age, L1 and Alu analyses have separate estimands and manifests in their study directories. |
| Gene age and conservation | Use the frozen gene-age mapping with the source supplement, HGNC and RefSeq. For hg38 phyloP, use the pinned genome tracks and matched same-gene locus cohorts. The [track manifest](../reproduction/experiments/phylop_evolutionary_depth_20261115/track_manifest.tsv) records UCSC sources. |
| TCGA and HPRC | Use authorized exact cohort inputs, native reference catalogues and sample callable regions where applicable. Several workflows build participant- or callset-level intermediates. Keep those outputs in authorized storage. Cohort-level plotting tables retain published estimates, null distributions and interval endpoints. |
| Comparative primates and case studies | Use the archived curated primary references, native chromosome sizes and search configuration. The comparative case studies require the authorized locus selection and the saved local and reciprocal cross-assembly flank alignments. |

The historical local mirror repair uses `DWIRF_MIRROR_REPAIR_ROOT` with the original matched scanner under `code/` and the matching `chr1.hs1.fa` in that workspace. Repackaging also requires the archived local and remote scanner provenance JSONs. The retained completion certificate is sufficient to check the published mirror catalogue provenance.

Full-genome sweeps, cohort analyses, alignments and null simulations can be expensive. Analysis requirements are separate from [figure requirements](requirements-figures.txt). See [analysis requirements](requirements-analysis.txt) and script imports for optional Python packages. Depending on the study, external tools include IRF 3.09, R/ggplot2, minimap2, MUMmer/dnadiff, bedtools, samtools, UCSC utilities, zstd and a C++ compiler. The Slurm and controlled-data workflows remain historical reproduction paths that require their original inputs.

## External sources

| Dataset | Reference or access path |
| --- | --- |
| Human references | Obtain GRCh38/hg38 and T2T-CHM13v2.0/hs1. Use the native mitochondrial and alternate-sequence policy of each catalogue. [UCSC downloads](https://hgdownload.soe.ucsc.edu/downloads.html) |
| Native annotations | Use the versions pinned by each study and preserve their coordinate conventions. [UCSC hs1 data](https://hgdownload.soe.ucsc.edu/goldenPath/hs1/) |
| Ape references | Match the curated primary assembly and chromosome labels in the [assembly manifest](../reproduction/experiments/t2t_primate_dwirf_comparison_20260913/config/nonhuman_primate_primary_assemblies.tsv). [T2T ape assemblies](https://github.com/marbl/Primates) |
| DW-IRF call and arm-union files | Reserved dataset DOI [10.5281/zenodo.24568340](https://doi.org/10.5281/zenodo.24568340). [Formats and filenames](../reproduction/catalogues/README.md) |
| External IR map | Use the Fernández-Luna et al. native hs1 map for the Alu threshold comparison. [Published data repository](https://github.com/MendelianGenomicsLIIGH/Genome-wide-maps-intrachromosomal-repeats-in-three-human-genome-assemblies) |
| TCGA | dbGaP study `phs000178.v11.p8`. Retrieve authorized GRCh38 SNV, CNA and SV products, then supply the exact cohort manifests. [NCI GDC access](https://gdc.cancer.gov/access-data/obtaining-access-controlled-data) |
| HPRC | Use Release 2 CHM13v2-based SNV/PAV VCFs, matching callable regions, and Release 2 Y assemblies. [HPRC data access](https://humanpangenome.org/hprc-data-release-2/) |

## Historical catalogue provenance

- **GRCh38/hg38.** The release identifies the GRCh38 base assembly (GenBank GCA_000001405.15). The checksum and patch provenance of the exact FASTA object used for the historical search remain unresolved. The retained compact catalogue and BED12 export were verified against the audited outputs.
- **T2T-CHM13v2.0.** The canonical chrY shard, call count, and arm coverage were verified. A complete historical chrY D-run status table was unavailable, so run-level completeness for that inverted-repeat sweep cannot be independently assessed. The separate CHM13 mirror-repeat sweep has its own completion certificate.
- **Non-human primates.** The six canonical catalogue hashes and collector summaries were verified. The deposit preserves the curated primary assembly definitions, archived production profile, and settings observed in retained rows. A complete per-task environment and run-status inventory was unavailable. Historical environment overrides and all executed D values cannot be independently reconstructed from the archived profile.

The processed figure build uses retained inputs. Exact genome-sweep and cohort reruns depend on the original reference objects, run records and authorized inputs.
