# TCGA Structural-Variant Breakpoints and IRs

## Question

Are cancer structural-variant breakpoints enriched in hg38 IR arms, and do linked breakpoints preferentially occupy both arms of the same IR at homologous within-arm positions?

## Cohort and aggregation

The available data comprise 2,335,956 generic `BND` records in 6,636 BEDPE callsets from 5,387 tumor samples. The supplied metadata listed 6,648 files from 5,395 tumors, but 12 files representing eight tumors were absent and were explicitly skipped. Each BEDPE file was analyzed as a separate callset. Callset statistics were then averaged within tumor and tumor statistics averaged across the cohort, giving every tumor equal total weight. The same hierarchy was applied in every null iteration. No calls were merged or fuzzy-deduplicated across workflows; no exact within-file duplicates were found.

## Event definitions and orientation

Any-arm means at least one linked breakpoint overlaps any IR arm. Exactly-one-arm and both-arm categories partition that relationship. Same-IR paired anchoring requires one breakpoint in each arm of the same catalogue IR. Multiple supporting mappings are retained, but each SV counts once per event category. Homologous offset uses reversed right-arm coordinates and the minimum `d` across supporting IRs.

The primary comparison figure (`any_single_paired`, retained filename) now shows **Any IR, any arm**; **Both breakpoints in arms, no same-IR pair**; and **Same IR, opposite arms**, matching CNA and HPRC inversions. The middle and right categories are disjoint; the first includes both. The middle includes any both-arm event without an opposite-arm match to any one IR, including same-arm or different-IR hits. Any valid paired IR mapping excludes an event from the middle category.

The middle category is inclusive both-arm minus same-IR paired within each original null iteration, preserving the original callset-then-tumor weighting and stored precision. Percentile endpoints are computed after subtraction. Displayed statistics and all 1,000 iterations are in `data/breakpoint_categories.tsv` and `data/breakpoint_categories_null_draws.tsv`; definitions/source hashes are in `data/breakpoint_category_definitions.json`. The old `single_arm.tsv` remains the exactly-one-breakpoint diagnostic and is no longer the middle bar.

All three enrichment values have 95% tumor-block bootstrap CIs from 5,000 resamples (seed 20261019). Each tumor carries its original within-tumor mean of evaluable callset rates; empty callsets are excluded as in the original engine. Original per-callset observed integer counts are in `data/breakpoint_category_callset_blocks.tsv`. The exact recount agrees with stored cohort values to the original serialization precision. Ratios use the fixed original circular-null mean. `plots/breakpoint_category_enrichment.pdf` shows these CIs, also bracketed above enrichment labels in the rate panel. Observed event percentages have no CIs; null bars show their 95% circular reference ranges only.

Raw `strand1`, `strand2`, `alt1`, and `alt2` values are retained. Orientation strata (`++`, `+-`, `-+`, `--`, interchromosomal, unknown) are descriptive and are not DEL/DUP/INV classifications. Caller/workflow identity was unavailable in the authoritative sample sheet, manifest, and generic BEDPE columns, so no caller comparison was fabricated.

## Null model

The fixed hg38 IR catalogue was compared with 1,000 callset- and chromosome-preserving circular shifts. One offset per callset/chromosome shifts every breakpoint on that chromosome. Intrachromosomal pairs therefore retain separation and clustering; interchromosomal pairs use the corresponding offset on each chromosome while remaining linked. Chromosome pairing and raw orientation are unchanged. The requested IR-pairing null was skipped.

## Results

The tumor-weighted any-arm rate was 21.558% versus a 14.861% null mean (1.451-fold, `p=0.000999`). The exactly-one-arm rate was depleted, 5.922% versus 8.540% (0.693-fold), while both-breakpoint arm overlap was enriched, 15.636% versus 6.321% (2.474-fold, `p=0.000999`).

The new both-breakpoints-in-arms **without a same-IR opposite-arm pair** rate is 13.5989% versus 6.29082% under the circular null (2.1617-fold).

Same-IR paired anchoring was 2.0368% versus 0.03026%, a 67.30-fold enrichment (`p=0.000999`), corresponding descriptively to 31,706 paired events. Among same-IR events, tumor-weighted median `d` was 0.0141 versus 0.2492 under the null. The observed fractions at `d<=0.05`, `0.10`, and `0.20` were 88.94%, 95.07%, and 98.13%, compared with 27.00%, 37.87%, and 53.17%; all had `p=0.000999` in the appropriate tail.

## Interpretation and reproduction

The results strongly support non-random linked breakpoint geometry at actual IR pairs. They do not identify authoritative SV classes or prove a specific repair mechanism. Validation checks and run parameters are retained alongside the results. Run `plot.py` for PDF and 300-DPI PNG figures.
