# T2T Mirror-Repeat Survey

## Method

The completed CHM13v2 mirror-repeat sweep uses DW-IRF `-mr` on chr1–22, X and Y: both arms ≥1,000 bp, D step 2,000 bp, W=1,200, interval size 1,200, tuple index 3 (t7). Every chromosome's planned D grid is covered by successful status records: **1,558,650/1,558,650**, verified on 7 November 2026. Five targeted chr1 values were rerun locally using scanner sources and reference sequence with SHA256 hashes identical to TACC, followed by chr1 recollection on TACC with the production exact-deduplication and containment rules. The baseline recollection independently reproduced the original chr1 catalogue.

Arms are converted from 1-based inclusive to BED coordinates and merged per chromosome, excluding spacers. Coverage uses the full 3,117,275,501-bp nuclear chromosome denominator. The completion certificate is `data/sweep_completion_certificate.json`; per-D exit codes, counts and provenance are retained with the repair experiment.

## Results

The completed catalogue contains **26,186 calls** covering **1,441,458 bp (0.04624096%)**. Mean arm length has median **1,246.0 bp** and range **1,000.5–7,974.5 bp**. Median spacer is **31,605,743.5 bp**; median identity is **80.3667%**. The IR-arm union covers **329.23443486×** as much sequence under the matched assembly denominator.

## Interpretation and reproduction

This is a descriptive comparison of the two catalogues under their stated search/filter parameters, without a positional null. Completion of the requested grid does not establish a mutational mechanism or structural folding. Direct and everted repeats are outside this survey. `plot.py` regenerates the chromosome coverage, genome total and arm/spacer plots as PDF and PNG.
