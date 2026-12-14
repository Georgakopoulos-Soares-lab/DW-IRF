# Manuscript figures

The approved PDF masters, processed data, artwork crops, and build code are in this directory. To rerun the analyses that generated the processed data, consult the [external inputs and historical workflow instructions](../../docs/reproduction.md#full-computational-reruns).

| Figure | Master | Inputs |
| --- | --- | --- |
| 1. Method and validation | [Figure 1](rendered/Figure_1.pdf) | [Benchmark](data/benchmark), [synthetic validation](data/validation), [curated chrY](data/curated_chry), [artwork](main/artwork) |
| 2. Human IR landscape | [Figure 2](rendered/Figure_2.pdf) | [Coverage](data/ir_coverage), [catalogue](data/ir_catalog), [genomic context](data/ir_context), [mirror repeats](data/mirror_repeats) |
| 3. Somatic variants | [Figure 3](rendered/Figure_3.pdf) | [TCGA SNV](data/tcga_snv), [TCGA CNA](data/tcga_cna), [TCGA SV](data/tcga_sv), [CNA length source](../experiments/fig3_source_data_20261106/share/fig3C_CNA_length_combined_gain_loss_wide.csv) |
| 4. Germline variants | [Figure 4](rendered/Figure_4.pdf) | [HPRC SNV](data/hprc_snv), [HPRC inversions](data/hprc_inversions), [paired geometry](data/paired_ir_geometry) |
| 5. Comparative apes | [Figure 5](rendered/Figure_5.pdf) | [Comparative summary](data/primate_comparison), [case studies](data/primate_case_study), [longest calls](data/primate_longest_ir), [artwork](main/artwork) |
| S1. Repeat composition and length-dependent Alu enrichment | [Figure S1](rendered/Figure_S1.pdf) | [Supplementary tables](supplementary/data) |
| S2. L1 architecture | [Figure S2](rendered/Figure_S2.pdf) | [Supplementary tables](supplementary/data) |
| S3. Germline inversion associations across breakpoint-confidence criteria and callsets | [Figure S3](rendered/Figure_S3.pdf) | [Supplementary tables](supplementary/data) |
| S4. Gene age and conservation | [Figure S4](rendered/Figure_S4.pdf) | [Supplementary tables](supplementary/data) |
| S5. Ape coverage and length distributions | [Figure S5](rendered/Figure_S5.pdf) | [Supplementary tables](supplementary/data), [chromosome coverage vectors](supplementary/assets) |

## Build from a checkout

Use Python 3.13 and Poppler's `pdftoppm`. From the repository root:

```sh
python -m pip install -r docs/requirements-figures.txt
python reproduction/figures/build.py
```

The build writes PDF, SVG, 600 dpi PNG, a combined preview per figure set, and panel manifests to `results/figures/`. Use `--set main`, `--set supplementary`, or `--output DIR` to select the set or destination. `main/` assembles the main figures. `supplementary/` contains the supplementary builder and [captions](supplementary/CAPTIONS.md). `shared/` holds common plotting code.

The main build uses the bundled high-resolution algorithm artwork and approved crops. To re-create the other crops, pass `--artwork-dir DIR` with the three files listed in the [original artwork checksums](main/ARTWORK_SHA256SUMS.txt). Clear the artwork and rendered figures before external distribution. [Publication material terms](../../docs/licensing.md#data-and-artwork)

The [analysis source bundles](data/README.md) include separate plotting commands for 16 topics. The supplementary [table extraction script](supplementary/prepare_data.py) can re-extract the 21 bundled tables from the original research evidence ZIP. The plotted values, the unplotted uncertainty estimates, and the S5 chromosome coverage panel are retained.
