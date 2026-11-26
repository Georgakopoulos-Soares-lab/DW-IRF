# IR Finder Validation

## Questions

This bundle contains two complementary validations: recovery of known synthetic inverted repeats by original IRF and DW-IRF, and an orientation-resolved audit of the large chrY P1 repeat used as a biological cross-check.

## Synthetic design

Known IRs were inserted into iid random DNA and an hg38 chr21-derived background (`chr21:19,000,000-31,727,400`, source coordinates). Each background contained 192 insertions: all combinations of 1, 5, 10, and 25 kb arms; 1, 10, 50, and 100 kb spacers; four error regimes; and three replicates. Error regimes were perfect, 3% substitutions, 3% substitutions plus 1% indels, and 8% substitutions plus 2% indels.

Both methods used scoring parameters `2 7 7 80 10 50`. Original IRF used `MaxLength=30000`, `MaxLoop=105000`, and `t7=120200`. DW-IRF searched the 15 unique expected displacements with `W=3000`, interval size 1,200, and tuple index 3. Strict recovery required at least 80% overlap of both truth arms, or at least 80% coverage of the truth arm union. A 50% paired-arm definition is retained in `recovery_detail.tsv`.

Original IRF recovered 192/192 insertions in each background. DW-IRF recovered 189/192 in random sequence and 191/192 in chr21 sequence. Every DW-IRF miss was a 1 kb-arm insertion in the most divergent 8% substitution plus 2% indel condition; recovery was 100% for arms at least 5 kb. Candidate burden in the chr21 background was 274 deduplicated calls for original IRF and 221 for DW-IRF.

## P1 orientation audit

The P1 audit aligned each left arm against both the right arm and its reverse complement and retained alignment orientation. The hg38 literature P1 coordinates showed 1,468,744 bp of inverted support and 23,799 bp of direct support, an inverted-support fraction of 98.41%. In contrast, the plus-strand hs1 liftOver intervals and the curated T2T P1 interval pair showed 0 inverted-support bases and 1,449,134 and 1,335,410 direct-support bases, respectively.

This does not invalidate the hg38 P1 palindrome. The hg38 left and right arms map to hs1 through opposite chain strands; extracting both mapped intervals on the hs1 plus strand changes their apparent relationship. The hg38 P1 is also a mosaic of several inverted blocks rather than one uninterrupted co-linear 1.45 Mb arm pair. Thus high unconstrained alignment identity alone must not be interpreted as inverted-repeat support.

## Interpretation and reproduction

The synthetic test supports high DW-IRF sensitivity for long arms under moderate divergence, with a limitation at the shortest, most divergent condition. The P1 audit validates the need for orientation-aware biological checks. Run `plot.py` to recreate the PDF and 300-DPI PNG figures from `data/`.

