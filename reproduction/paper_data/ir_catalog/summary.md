# CHM13v2 Inverted-Repeat Catalogue Geometry

## Question and data

How do retained DW-IRF call counts, arm lengths, and spacer lengths vary across the T2T-CHM13v2 nuclear chromosomes? The source is the completed full-genome sweep used by the coverage and association analyses.

## Method

Per chromosome, the sweep collector reports the number of retained calls and descriptive arm/spacer distributions. Arm length is the mean of the two reported arm lengths. The compact figure shows call count, median arm length, and median spacer length for chr1-22, chrX, and chrY. These are descriptive catalogue properties; no null model is used. Counts include overlapping and redundant calls and therefore should not be interpreted as independent genomic loci.

## Results and interpretation

The nuclear catalogue contains 12,883,974 retained calls. Median arm length is generally about 1.6-2.7 kb on most chromosomes but rises to 4.74 kb on chr21; median spacers vary from about 1.81 Mb on chr21 to more than 63 Mb on chr2. ChrY is distinct, with a 2.68-kb median arm, 9.25-Mb median spacer, and unusually high arm-union coverage documented in the separate coverage bundle.

`plot.py` regenerates the PDF and 300-DPI PNG from `data/chromosome_summary.tsv`.
