# HPRC Germline SNV Enrichment in IR Arms

## Question

Are germline SNVs enriched in long inverted-repeat arms relative to callable non-IR sequence in HPRC Release 2 individuals?

## Cohort and filtering

The primary cohort contains 230 HPRC2 individuals with merged linear-reference CHM13v2 callsets; the separately processed HG002 benchmark sample is excluded. The analysis includes chr1-22. Sample-called records must have `FILTER=PASS` and one-base A/C/G/T REF and ALT alleles. Within an individual, each chromosome-position is counted once. All called non-reference alleles at a retained multiallelic site must be SNVs. No `CALLERS` or `NCALLERS` support threshold was applied.

The fixed IR target is the merged union of CHM13v2 DW-IRF left and right arm bases; spacers are excluded. It comprises 69,229 intervals and 400,820,463 autosomal bp. For each individual, SNV density inside the intersection of IR arms and that individual's dipcall confident region is compared with density in callable non-IR sequence.

## Null and weighting

The positional null uses 1,000 iterations. In each iteration, the complete merged IR-arm mask receives one circular offset per chromosome and wraps at the chromosome end; the sample-specific callable masks and SNVs remain fixed. This preserves mask length and internal clustering. One independently seeded PCG64 stream was used per chromosome with base seed 20260912.

The primary statistic is calculated per individual and then averaged, so each individual has weight `1/230`. Pooled counts are descriptive. The six canonical substitution-class table is observed-only and has no class-specific null.

For the figure revision of 2026-10-17, the 2.5th and 97.5th percentiles were
recomputed directly from the retained 1,000 iteration statistics, reproducing
the original null summaries. These are **95% circular-shift reference intervals**,
not confidence intervals for the null mean. The genome-wide and chromosome
plots show them explicitly. Observed values are point statistics with **no
reported confidence interval or error-bar artist**. Their interval endpoints
are recorded as **NA**, not zero. Missing endpoints produce no interval; a real
finite zero endpoint remains distinct from missing data. The earlier unsolicited
observed bootstrap calculations are archived in the experiment results and are
not used by these figures. Methods and checks are retained in
`data/interval_audit.tsv`; no SNV calling or null simulation was rerun.

## Results

Across 890,465,638 callable SNV positions, the individual-mean density was 2,079.49 SNVs/Mb in IR arms and 1,385.27 SNVs/Mb outside them. The observed individual-mean enrichment was 1.50245. The circular-null mean was 1.01311 with a 95% interval of 0.96986-1.06151, giving an observed/null ratio of 1.48301 and upper-tail `p=0.000999`.

Twenty-one of 22 chromosomes were above all 1,000 chromosome-specific shifts. Chr16 was the exception, with observed enrichment 0.9889 and upper-tail `p=0.3946`. All six canonical substitution classes were enriched in the observed-only analysis (individual means 1.421-1.714).

## Interpretation and reproduction

Germline SNVs are strongly associated with the genomic placement of long IR arms. Sequence context, repeat composition, and regional mutation-rate covariates remain possible explanations, so the result is not by itself causal. Run `plot.py` for PDF and 300-DPI PNG figures; parameters, seeds, validation checks, and per-sample values are retained in `data/`.
