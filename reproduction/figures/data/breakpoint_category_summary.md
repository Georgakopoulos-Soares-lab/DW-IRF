# Revised breakpoint categories — 2026-10-18

The middle category is **both breakpoints in arm sequence with no opposite-arm match to any one catalogue IR**. It is disjoint from the same-IR opposite-arm category; together they equal the original inclusive both-arm category. Any-arm includes both and exactly-one-arm hits. The middle category may contain same-arm hits and different-IR hits, and should not be called “different IRs only.” Multiple IR mappings never put an event in both middle and paired categories.

No IRF, annotation reconstruction, new circular simulations, or pairing-null analysis was run. The complement was calculated within each of the original 1,000 null iterations before taking percentiles. Observed point estimators and original cohorts were retained.

Null brackets below are central 95% reference ranges of the circular distribution. Enrichment brackets are pointwise 95% percentile CIs from 5,000 block-bootstrap draws, divided by the fixed original null mean. The latter represent sampling uncertainty conditional on that mean; they do not combine null-distribution spread with sampling uncertainty. CNA blocks are patients (all original aliquots retained), TCGA SV blocks are tumors (callsets averaged within tumor), and HPRC blocks are individuals. Observed event percentages have no reported CIs; missing endpoints are NA.

| Analysis | Category | Observed (%) | Null mean [95% range] (%) | Enrichment [95% CI] |
|---|---|---:|---:|---:|
| TCGA CNA | Any IR, any arm | 31.4913 | 16.9609 [16.9294, 16.9936] | 1.8567 [1.8144, 1.8997] |
| TCGA CNA | Both breakpoints in arms, no same-IR pair | 9.7516 | 4.0660 [4.0439, 4.0878] | 2.3983 [2.3337, 2.4642] |
| TCGA CNA | Same IR, opposite arms | 0.6387 | 0.1022 [0.1007, 0.1036] | 6.2475 [6.0294, 6.4655] |
| TCGA SV | Any IR, any arm | 21.5580 | 14.8613 [14.7431, 14.9812] | 1.4506 [1.4312, 1.4704] |
| TCGA SV | Both breakpoints in arms, no same-IR pair | 13.5989 | 6.2908 [6.2028, 6.3770] | 2.1617 [2.1194, 2.2067] |
| TCGA SV | Same IR, opposite arms | 2.0368 | 0.0303 [0.0264, 0.0358] | 67.3022 [65.6331, 68.9777] |
| HPRC inversions | Any IR, any arm | 90.4226 | 15.0990 [14.0999, 16.1861] | 5.9886 [5.9446, 6.0317] |
| HPRC inversions | Both breakpoints in arms, no same-IR pair | 30.3430 | 2.8409 [2.3532, 3.3196] | 10.6807 [10.3004, 11.0544] |
| HPRC inversions | Same IR, opposite arms | 53.9872 | 0.0835 [0.0167, 0.1776] | 646.4425 [633.2822, 659.4695] |

Each bundle has `data/breakpoint_categories.tsv`, the 3,000 matched null values in `data/breakpoint_categories_null_draws.tsv`, all 5,000 × 3 enrichment bootstrap draws in `data/breakpoint_category_ratio_bootstrap_draws.npz`, and source/method/validation JSON files. The additional TCGA SV per-callset count table permits exact reconstruction of its tumor weights, excluding empty callsets exactly as in the original engine.

Rate panels retain null-only whiskers. Separate `plots/breakpoint_category_enrichment.pdf` and `.png` figures show confidence intervals on enrichment ratios. HPRC inversion and TCGA SV enrichment figures use a logarithmic y-axis because their same-IR enrichment is much larger. Original inclusive both-arm diagnostics remain available and are not the revised middle category.

The six rate/enrichment figures were visually inspected. Numeric and artist audits check 9,000 null values, all nine bootstrap CIs, source hashes, null-only rate whiskers, observed NA handling, and labels. The broader interval audit passed across 42 rendered figures.
