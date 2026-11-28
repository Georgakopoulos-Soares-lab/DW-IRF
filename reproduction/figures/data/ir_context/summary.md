# IR Genomic Context and Substrate Geometry

## Questions

Where do long T2T-CHM13v2 IR arms occur relative to genes, and what sequence substrates and geometries characterize the catalogue?

## Enrichment method

The target is the merged union of DW-IRF left and right arm intervals from chr1-22, chrX, and chrY; spacers are excluded. RefSeq gene bodies, exons, introns, and intergenic sequence were derived from the CHM13v2 GFF3. Base-pair-weighted enrichment is the fraction of IR-arm union in an annotation divided by that annotation's genome-wide fraction. Results are reported genome-wide and by chromosome.

Significance uses 1,000 chromosome-wise circular shifts of the complete merged IR-arm mask with seed 1. Each chromosome's shifted mask wraps at its boundary and retains its total length and internal interval structure. The annotation tracks remain fixed. Empirical upper- and lower-tail p-values and the shifted log2-enrichment interval are retained in the source tables used to make the compact plot tables.

## Substrate classification

Each of the 12,883,974 catalogue IRs was classified from overlap with RepeatMasker and segmental-duplication annotations. The primary 50% rule assigns a substrate class when an annotation accounts for at least half of the relevant arm sequence. Geometry summaries report arm length, spacer length, identity, indel percentage, and distance to centromere. Bootstrap 95% intervals for class medians are retained in `substrate_geometry.tsv`. Detailed RepeatMasker class/family enrichment plots are intentionally omitted from the paper-facing bundle at this stage. The consolidated enrichment figure retains the genome-wide RepeatMasker-region result alongside the four genomic-context annotations.

## Results

IR arms were depleted from gene bodies (0.552-fold), exons (0.485-fold), and introns (0.565-fold), but enriched in intergenic sequence (1.505-fold); each was beyond all 1,000 shifts in the corresponding direction (`p=0.000999`). The chromosome-level table shows that the strength of these associations varies substantially across the genome.

IR arms were also enriched 1.627-fold in RepeatMasker regions (`log2 enrichment = 0.703`; empirical `p=0.000999`). The consolidated figure presents this result with exon, gene-body, intron, and intergenic enrichment. It excludes the separate TCGA mutation-enrichment question.

Under the primary substrate rule, 68.70% of calls were composite-repeat associated, 16.27% were same-subfamily TE dominated, and 14.94% were satellite dominated. Inverted segmental duplications accounted for 0.059% as a mutually exclusive primary class. Satellite-dominated calls had longer median arms (2,654.5 bp), shorter median spacers (2.665 Mb), and lower median identity (80.28%) than the composite and same-subfamily TE classes.

## Interpretation and reproduction

The catalogue is concentrated in intergenic sequence, with marked chromosome-to-chromosome heterogeneity. These are positional associations and do not establish that any annotation caused IR formation. Run `plot.py` to regenerate all PDFs and 300-DPI PNGs from the compact tables.
