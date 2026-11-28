# TCGA CNA Association with Inverted Repeats

## Question

Are copy-number-alteration boundaries preferentially anchored in the arms of the same hg38 inverted repeat, rather than merely spanning an IR because the CNA is long?

## Data and event definitions

The analysis contains 22,991,924 gain/loss CNA segments on the hg38 nuclear chromosomes. Each segment contributes linked start and end breakpoints. The primary comparison now uses three categories, consistently with TCGA SV and HPRC inversions:

- **Any IR, any arm:** at least one breakpoint overlaps any IR arm.
- **Both breakpoints in arms, no same-IR pair:** both overlap arm sequence, but no catalogue IR supports them in its opposite arms.
- **Same IR, opposite arms:** at least one IR supports one breakpoint in each of its opposite arms.

The second and third categories are disjoint and sum to inclusive both-breakpoint arm overlap. The first includes both, plus events with exactly one breakpoint in arm sequence. Any valid opposite-arm same-IR match excludes an event from the middle category even if other IR mappings exist. The middle category can include same-arm hits or different-IR hits without an opposite-arm same-IR match. Each event is counted once per category.

The new statistics and all 1,000 matched null iterations are in `data/breakpoint_categories.tsv` and `data/breakpoint_categories_null_draws.tsv`. The middle statistic is calculated as both-arm minus same-IR paired within each original iteration, before computing percentiles. Original estimators, cohorts, and simulations are retained. The former `single_genomewide.tsv`/`single_by_chrom.tsv` metric is historical: it tests an arm hit with the partner outside that particular IR's full span. It is neither the new middle category nor exactly-one-breakpoint overlap. Inclusive both-arm and exactly-one-breakpoint diagnostics are retained separately.

For a same-IR match, normalized arm positions are `uL=(bL-Lstart)/Llength` and `uR=(Rend-bR)/Rlength`; the homologous offset is `d=abs(uL-uR)`. Thus `d` is unitless and ranges from 0 to 1. Smaller values mean more similar positions in the reverse-complementary arms. Multiple matches retain all mappings but use the minimum event-level `d`.

The boundary-distance analysis separately measures breakpoints inside arms or within 0-1, 1-10, 10-50, and 50-100 kb of inner and outer arm ends. The superseded interval-overlap-only analysis is excluded from this paper-facing bundle because long CNAs passively contain many IRs and that statistic is not mechanistically specific.

## Null models

The primary null comprises 1,000 sample- and chromosome-preserving circular shifts. Both boundaries of each CNA shift together by the same sample/chromosome offset and wrap at chromosome ends, preserving length, chromosome, gain/loss label, breakpoint linkage, and within-sample clustering.

The paper figures and paper-data tables use **only the circular-shift null**.
The historical IR-pairing permutation analysis is retained in its original
experiment archive and is not used in this bundle.

## Confidence and reference intervals

For the 2026-10-17 revision, null summaries and 2.5th/97.5th percentiles are
recomputed from the original integer per-iteration circular-shift traces.
These **95% null reference intervals** describe the spread of randomized
statistics; they are not confidence intervals for the null mean.

Observed event percentages and offsets are fixed measured values with no
confidence intervals. Their comparison panels show blue observed bars and
orange circular-null mean bars, with a central 95% null reference interval on
the orange bars only. Full distributions of all 1,000 primary circular draws
appear in `plots/primary_null_distributions.pdf`.

Enrichment-ratio figures use 95% percentile confidence intervals from
5,000 patient-block bootstrap resamples (base seed 20261017). CNA aliquots are
grouped by the 12-character TCGA patient barcode; each selected patient carries
all their original aliquot/event records. This preserves the event-pooled
estimator and accounts for dependence within patients without changing the
original event deduplication. Ratio interval coverage includes every plotted
all-CNA chromosome summary and genome-wide length class. Gain/loss-specific
and chromosome-by-length summaries retain their circular-null intervals but
are not given uncomputed ratio bootstrap intervals.

For observed/null ratio plots, observed bootstrap endpoints are divided by the
fixed circular-null mean. This is distinct from a band for the null distribution.
The original 0.01-bin homologous-offset median definition is retained; its
ratio interval may be degenerate at that resolution. The controlled research archive retains the exact patient-block counts and histograms. See interval
methods in `data/interval_methods.json` and ratio endpoints in
`data/ratio_bootstrap_intervals.tsv`. All 9,000 primary null statistics (nine
metrics × 1,000 shifts) are in `data/primary_circular_null_draws.tsv`. They
reproduce the existing means and percentile endpoints.
`plots/primary_null_distributions.pdf` shows nine distributions on individual zoomed axes; the former outside-IR-span metric is replaced there by the new both-arm complement. Its 1,000 draws are in `data/breakpoint_categories_null_draws.tsv`, while the original nine raw metric traces remain unchanged.

`plots/breakpoint_category_enrichment.pdf` shows all three revised enrichment values with 95% patient-block bootstrap CIs (5,000 draws, seed 20261018), conditional on the fixed circular-null mean. These intervals apply to ratios only. Their endpoints and source/count checks accompany the category table in `data/breakpoint_category_enrichment_intervals.json`.

The trace audit found one malformed stored boundary row and 21 incomplete
secondary loss-specific boundary cells. Their chromosome and genome-wide
intervals use 999 complete draws, excluding incomplete contributions instead
of filling them in. **Every plotted all-CNA summary retains 1,000 complete
draws**, and its original null summary reproduces. Details are in
`data/null_trace_completeness.json` and `secondary_null_trace_corrections.json`.

## Results

Genome-wide, 31.49% of CNAs had at least one breakpoint in an arm versus 16.96% under circular shifts (1.857-fold). Both-breakpoint arm overlap **without** any same-IR opposite-arm pair occurred for 2,242,080 events (9.7516%) versus 4.06596% under the null (2.398-fold). Same-IR opposite-arm anchoring occurred for 146,842 events (0.6387%) versus 0.1022% under circular shifts, a 6.25-fold enrichment (`p=0.000999`). The latter two counts sum to the original inclusive both-arm count of 2,388,922 (10.39%).

The ratio bootstrap cohort comprises 8,529 patients carrying 10,722 original
aliquots. Observed percentages are reported without confidence intervals.

Paired events had median `d=0.085`, compared with 0.175 under circular shifts.
The fraction with `d<=0.05` was 38.04%, versus 27.01% under circular shifts.
The genome-wide homology tests were significant at the resolution of that null.

## Interpretation and reproduction

The strongest result is breakpoint localization, including paired boundaries at
corresponding positions. The circular-shift null is a spatial baseline and does
not isolate effects of inverted orientation from sequence context or variant
ascertainment. Run `plot.py` for PDF and 300-DPI PNG figures with explicit
full circular-null distributions, null reference intervals, and confidence
intervals on enrichment ratios only.
