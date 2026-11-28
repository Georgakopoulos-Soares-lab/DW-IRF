# Inverted-Repeat Genome Coverage

## Question

What fraction of each chromosome and the nuclear genome is covered by the union of long inverted-repeat arms, where along chromosomes is that coverage concentrated, how does it differ between hg38 and T2T-CHM13v2, and how does it compare with long mirror repeats?

## Method

DW-IRF calls were converted from 1-based inclusive arm coordinates to 0-based half-open intervals. Only left and right arms were used; spacer sequence was excluded. Overlapping or directly adjacent arm intervals were merged before counting union bases. Analyses include chr1-22, chrX, and chrY and exclude chrM. Percent coverage is `100 * merged arm-union bp / chromosome bp`.

The T2T catalogue is the completed CHM13v2 full-genome sweep. The hg38 comparison uses its corresponding full-genome DW-IRF catalogue. No statistical null is needed for this descriptive coverage calculation. The position plot calculates merged IR-arm coverage in consecutive 1-Mb bins and marks the midpoint of each active centromeric higher-order-repeat array. The separate sensitivity analysis removes T2T IR calls with spacer length below 1,000 bp before rebuilding the arm union.

For context, the completed CHM13v2 mirror-repeat sweep was processed with the same arm-only union definition. Mirror coverage is plotted separately because its values differ from IR coverage by more than two orders of magnitude.

## Results

The T2T catalogue contains 12,883,974 IR calls. Its 25,767,948 raw arm intervals collapse to 78,146 merged intervals covering 474,577,610 bp, or 15.2241% of the 3,117,275,501 bp nuclear genome. The hg38 catalogue contains 11,768,377 calls and covers 333,671,335 of 3,088,269,832 bp, or 10.8045%.

Excluding the 1,535 T2T calls with spacers below 1 kb leaves 12,882,439 calls and 474,046,946 union bp, or 15.2071% of the genome. The 0.017 percentage-point change shows that short-spacer calls contribute negligibly to total T2T arm-union coverage.

The completed mirror-repeat catalogue contains 26,186 calls and covers 1,441,458 bp, or 0.04624% of CHM13v2. All 1,558,650 planned D values have successful completion records. IR arms cover 329.23443486× as much sequence under the same assembly denominator. The position profile reveals sharp local IR-arm coverage peaks, many near centromeric sequence, against a much lower chromosome-wide baseline.

## Interpretation

Long IR arms cover substantially more of CHM13v2 than hg38 under these catalogues and parameters. Because assembly sequence, chromosome structure, and catalogue generation can all contribute, the side-by-side coverage is descriptive and should not by itself be called a biological enrichment test.

## Reproduction

`data/` contains chromosome and genome totals, 1-Mb position bins, centromere coordinates, assembly comparisons, spacer-filtered results, and mirror-repeat coverage. `plot.py` regenerates all PDFs and 300-DPI PNGs.
