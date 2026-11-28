# Primate T2T inverted-repeat comparison

This bundle compares retained DW-IRF calls across six non-human T2T primary
assemblies and the existing T2T-CHM13v2.0 human catalogue. Human DW-IRF was not
rerun.

Coverage is the merged union of left- and right-arm bases only. Spacers are
excluded, and bases shared by overlapping calls are counted once. Genome
denominators contain the nuclear primary chromosome set recorded in
`data/chromosome_arm_coverage.tsv`.

## Main outputs

- `data/genome_summary.tsv`: genome size, retained call count, calls per Gb,
  merged arm-union bp and fraction, and exact median and maximum mean-arm length.
- `data/chromosome_arm_coverage.tsv`: retained calls and merged arm coverage for
  every primary chromosome.
- `data/largest_ir_by_genome.tsv`: the longest retained call per genome, with
  1-based inclusive arm coordinates, both arm lengths, spacer, identity, and score.
- `data/longest_ir_synteny.tsv`: human-synteny assignments for the seven longest
  calls. The siamang assignment uses arm position on the published SSY8 ideogram.
- `data/longest_ir_pairwise_similarity.tsv`: best of the four possible arm-pair
  minimap2 `asm20` comparisons for every pair of longest retained IRs.
- `data/longest_ir_all_arm_similarity.tsv`: all four arm-pair comparisons for
  every pair of longest retained IRs.
- `data/chimp_bonobo_longest_ir_arm_pairs.tsv`: all four arm-pair comparisons for
  the only same-synteny candidate, the chimpanzee and bonobo HSA19 calls.
- `plots/primate_chromosome_arm_coverage.pdf`: chromosome and whole-genome arm
  coverage with values shown above every bar.
- `plots/primate_genome_ir_summary.pdf`: whole-genome arm coverage, median arm
  length, and retained call count.
- `plots/primate_longest_ir_similarity.pdf`: 7 x 7 matrix comparing the single
  longest retained IR in each genome. Cell values are alignment identity
  multiplied by the smaller of the two aligned-arm fractions; this prevents a
  short high-identity fragment from representing two approximately 2 Mb arms.
- `data/validation.json`: source, integrity, denominator, and aggregation checks.

## Key values

| Species | Assembly | Arm coverage | Median arm | Retained IRs |
|---|---|---:|---:|---:|
| Human | T2T-CHM13v2.0 | 15.22% | 1.77 kb | 12.88 M |
| Chimpanzee | mPanTro3_v2.0_pri | 14.39% | 1.84 kb | 13.70 M |
| Bonobo | mPanPan1_v2.0_pri | 15.40% | 1.81 kb | 14.51 M |
| Gorilla | mGorGor1_v2.0_pri | 23.26% | 1.48 kb | 41.71 M |
| Sumatran orangutan | mPonAbe1_v2.0_pri | 18.01% | 1.69 kb | 42.90 M |
| Bornean orangutan | mPonPyg2_v2.0_pri | 17.37% | 1.57 kb | 46.00 M |
| Siamang | mSymSyn1_v2.1_pri | 21.08% | 3.21 kb | 29.00 M |

Run `python reproduction/figures/data/plotter.py primate_comparison` from the repository root
in the analysis environment to regenerate the plots.

## Synteny sources

- The [T2T Primates assembly documentation](https://github.com/marbl/Primates)
  defines `_hsaN` as the human homologous chromosome suffix where applicable.
- The siamang chromosome 8 interpretation follows Figure 2 of
  [Capozzi et al. (2012)](https://doi.org/10.1101/gr.138651.112), which maps
  SSY8 as a mosaic chromosome with terminal HSA14 and HSA2q blocks.
