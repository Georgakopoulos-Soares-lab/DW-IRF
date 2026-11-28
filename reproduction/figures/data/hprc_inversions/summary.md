# HPRC PAV Inversions Bounded by IRs

## Question

Are authoritative germline inversions, particularly large inversions, preferentially bounded by both arms of the same long CHM13v2 inverted repeat and at homologous positions within those arms?

## Cohort, coordinates, and filtering

The analysis uses 231 HPRC Release 2 per-sample PAV CHM13v2 callsets, excluding the HG002 benchmark. Full joint VCFs were staged incrementally, reduced to compact inversion records, checked, and deleted. Primary records satisfy `FILTER=PASS`, `SVTYPE=INV`, non-reference genotype, chr1-22, `SVLEN>=50`, and confident coverage of both cut sites.

Inspected PAV records use an anchor at VCF `POS`, positive `SVLEN`, and no `INFO/END`. The analyzed 0-based cut coordinates are therefore `b1=POS` and `b2=POS+SVLEN`. The CHM13v2 DW-IRF catalogue is used directly. Arm membership treats a cut at either BED boundary as overlapping the arm.

## Outcomes and null

Any-arm means at least one cut overlaps arm sequence; both-arm means both cuts overlap arm sequence; same-IR requires the two cuts to occupy opposite arms of one catalogue IR. Homologous offset reverses the right arm: `d=abs((bL-Lstart)/Llength - (Rend-bR)/Rlength)`. All supporting mappings are retained, while the minimum `d` is used per inversion.

The primary genome-wide comparison now shows **Any IR, any arm**; **Both breakpoints in arms, no same-IR pair**; and **Same IR, opposite arms**, matching CNA and TCGA SV. Middle and right categories do not overlap and sum to inclusive both-arm overlap. Any valid opposite-arm same-IR match excludes an inversion from the middle category even when it has other IR mappings. Same-arm or different-IR hits without a same-IR opposite-arm match remain in the middle category. Any-arm includes both categories and exactly-one-cut arm hits.

`data/breakpoint_categories.tsv` and `data/breakpoint_categories_null_draws.tsv` retain the new summaries and 1,000 original null iterations. Both-arm minus same-IR paired counts are subtracted within each individual for observed rates and within each original iteration for null rates, preserving equal individual weight. Null percentiles are calculated after subtraction; no new simulations are needed. Original inclusive both-arm size plots and tables remain inclusive diagnostics.

The new middle category has an individual-mean observed rate of 30.3430% versus 2.84092% under the null. All three revised enrichment values have 95% individual-block bootstrap CIs from 5,000 resamples (seed 20261020), conditional on the fixed null mean, shown in `plots/breakpoint_category_enrichment.pdf`. Observed inversion percentages have no reported CIs; rate-panel whiskers show the central 95% null reference range only.

Size bins are 50 bp-1 kb, 1-10 kb, 10-100 kb, 100 kb-1 Mb, and at least 1 Mb, plus aggregate thresholds of at least 50 bp and at least 1 kb. The 1,000-iteration null circularly shifts each inversion as a linked pair within its original individual and chromosome. Offsets that wrap the linear event or place either cut outside the individual's confident domain are rejected and resampled. Individual statistics are averaged with equal weight. No IR-pairing null was run.

## Results

The dataset contains 4,738 inversions: 100, 622, 1,618, 2,273, and 125 across the five size bins. For all inversions at least 50 bp, the individual-mean any-arm rate was 90.42% versus 15.10% under the null (5.99-fold); the both-arm rate was 84.33% versus 2.924% (28.84-fold); and the same-IR rate was 53.99% versus 0.0835% (646.4-fold). Each rate had `p=0.000999`. Descriptively, 2,571 inversions matched the two arms of the same IR.

Same-IR counts by size were 0, 475, 955, 1,104, and 37. Their observed median `d` values were undefined, 0.00883, 0.01146, 0.02647, and 0.11710. Genome-wide median `d` was 0.00859 versus a null mean of 0.26976; 83.51% of observed paired inversions had `d<=0.05` versus a null mean of 23.32%.

The conditional homology null is sparse: only 3,973 same-IR event matches occurred across all 1,000 shifts (mean 3.973 per iteration), compared with 2,571 observed events. Predictive iteration intervals are consequently wide. `homology_null_audit.tsv` reports both those predictive intervals and the narrower Monte Carlo confidence interval for the estimated null mean; the homology figure uses the latter and labels observed paired-event counts. Size-specific homology p-values are limited by sparse support and are not uniformly significant, especially for inversions at least 1 Mb.

## Interpretation and reproduction

The positional enrichment for same-IR boundaries is exceptionally strong. Homologous correspondence is also pronounced genome-wide, but its size-stratified uncertainty must be reported with the paired counts and effective null support. Run `plot.py` for PDF and 300-DPI PNG figures; compact inversion records, mappings, per-sample statistics, seeds, and validation metadata are retained.
