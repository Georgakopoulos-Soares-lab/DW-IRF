# Curated chrY inverted repeats and HPRC P1 orientation

## Question

How completely does the T2T-CHM13v2 full-genome DW-IRF sweep recover each of the 12 curated chrY palindrome and inverted-repeat loci (P1-P8 and IR1-IR4)?

## Method

Curated CHM13v2 coordinates were compared with full-sweep calls on chrY. A sweep call was retained as a locus-level match when both of its arms overlapped the corresponding curated arms by at least 80%. The detailed table retains every retained call. Because several overlapping calls can describe different pieces or redundant versions of one large locus, arm recovery is calculated from the union of retained call intervals within each curated arm.

The figure reports both the number of initially overlapping sweep calls and the number passing the paired 80% arm-overlap filter. Recovery is the mean of left- and right-arm union coverage percentages. This is a curated-reference validation, not a positional enrichment test, so no null model is used.

## Results

Nine loci classified as validated full-arm IRs were recovered at 98.46-100% mean arm coverage. IR3 was recovered at 86.40%; IR4 at 94.89%; IR1 at 87.22%. P3 showed asymmetric/fragmented recovery (88.46% mean), while the very large P1 locus had only 14.21% mean arm recovery despite many local matches. The initial 674 P1 overlaps collapsed to 65 retained matches, illustrating why call counts and union coverage must be interpreted together.

## Interpretation and reproduction

DW-IRF robustly recovers most curated chrY IR arms but represents P1 as many local calls rather than one complete megabase-scale pair. `plot.py` regenerates the PDF and 300-DPI PNG from the compact summary table; exact retained mappings and curated coordinates are included in `data/`.

## HPRC P1 orientation

The HPRC Release 2 screen analyzed the chrY-bearing assembly from each of 115 non-reference male individuals. Classification was calibrated to the GRCh38 IR and T2T/hs1 DR controls. The paper-facing figure includes only conclusive orientation calls: 26 samples support an inverted repeat and 2 support a direct repeat. The 18 complex and 69 unresolved samples are excluded from the plotted counts.

`hprc_p1_orientation_support.tsv` is the compact input for this figure. Its counts come from `experiments/p1_hprc_all_haplotypes/results/p1_hprc_orientation_results.tsv`.
