# TCGA Somatic Mutation Events in Native hg38 IR Arms

## Question

Are TCGA somatic mutation events overrepresented in hg38 genomic sequence covered by native hg38 long inverted-repeat arms, genome-wide and across cancer/tissue groups?

## Method

The analysis aggregates 830,199,114 TCGA somatic mutation events from 8,942 input callsets. The annotation is the merged union of native hg38 long-IR arm sequence from the hg38 DW-IRF archive; spacers are excluded. The union covers 333,671,335 of 3,088,269,832 nuclear-genome bases (10.8045%). Each event is counted as inside or outside that fixed arm union. Enrichment is the observed fraction of events in IR arms divided by the fraction of genome bases in IR arms.

Cancer and tissue summaries use the same denominator definition. `genome_track.tsv` contains binned event density for the whole-genome plot and `centromeres.tsv` supplies plotted centromere positions.

The 2026-10-17 figure revision adds **95% patient-block bootstrap confidence
intervals**, using 5,000 resamples (base seed 20261017). Original accepted
mutation-event intervals are recounted per patient and cancer against the same
native hg38 IR-arm union. Each resample carries all events belonging to its
selected patients. Enrichment is recomputed as the pooled IR-event fraction
divided by the fixed IR genomic coverage, preserving the original point
estimator. Genome-wide, cancer, and tissue intervals are percentile intervals;
log2 endpoints are the log2-transformed fold endpoints. The authorized research archive retains per-patient inputs.
`bootstrap_intervals.tsv` contains the cohort-level results. These sampling
intervals do not provide a spatial or covariate-matched null.

No circular-shift or sequence-context-matched null was run for the TCGA somatic mutation-event analysis. The expected value is genome-wide base coverage. Accordingly, these figures describe spatial association and do not adjust for trinucleotide composition, mappability, replication timing, tumor mutation burden, or sample-level dependence.

The source parser accepted mutation strings of the form `chromosome:start-end:REF:ALT` and used the parsed interval for overlap testing. The compact local outputs do not retain REF/ALT lengths, so the SNV/indel/composite breakdown must be audited from the original source TSVs before this result is described as strictly SNV-specific.

## Results

Of 830,199,114 events, 132,364,667 (15.9437%) occurred in native hg38 IR arms, compared with 10.8045% genomic coverage. This corresponds to 1.4757-fold enrichment (`log2=0.5614`). The cancer and tissue tables retain event counts and enrichment values for every plotted group; 30 of 32 cancer labels were above one-fold, with TCGA-COAD, TCGA-STAD below one-fold. At tissue level, 23 of 25 groups were above one-fold, with Colon, Stomach below one-fold.

The genome-wide patient-bootstrap 95% CI is **1.4341–1.5220**, based on
8,942 patients. Group intervals are pointwise rather than simultaneous across
all cancers or tissues.

## Interpretation

Somatic mutation events are associated with the genomic locations occupied by native hg38 long IR arms. This analysis alone cannot distinguish an IR-related mutational process from the sequence composition and genomic contexts in which IRs occur. Mechanistic or significance claims should therefore rely on a covariate-aware null in future work.

## Reproduction

Run `plot.py` to regenerate the cancer, tissue, and genome-track plots as PDF and 300-DPI PNG files.
