# Targeted orthologous-copy validation

The 200-locus pilot remains unrun. This revision uses the same 15 loci plus C034, C022 and C187. It evaluates copy placement separately from the prior sequence evidence for an inverted or direct pair.

## Input audit and method

Reused the saved whole-genome arm PAFs and split external-flank placement groups, the same seven minimap2 indexes on Vista, CHM13 sequence and nonhuman primary TwoBit assemblies. The earlier case study supplies candidate windows and independently validated target-pair homology, but does not establish reciprocal identity of both individual copies. No additional genome-wide synteny/liftover resource was used. The prior reports and preserved alignment evidence remain unchanged.

For each arm separately, extract 2 kb and 10 kb immediately adjacent upstream and downstream sequence. Align with alternatives retained. Each candidate arm block is checked for two nearby anchors on the same chromosome, strand and in the expected order; boundaries must be within 2 kb of the block with no more than 500 bp intrusion. Anchor alignments require >=65% query coverage and >=80% identity. Forward unique support requires one distinct qualifying hit per anchor and MAPQ >=30. Extract the target anchors and map them back to CHM13; both must return uniquely with the expected strand and at least 60% interval overlap, MAPQ >=30. Multiple scales corroborate one copy, not two. A candidate must be in a single retained broad placement; pair orthology is not accepted if more than one broad group remains. The final pair must consist of distinct locally supported copies matching the previous directly aligned blocks. Pair identity plays no role in selecting copies. Previously supported native overlap does not override this anchor decision.

This is a conservative assessment of **reported** mappings, not a proof that all paralogs are absent. Minimap2 can omit alignments; local split anchors are not chained in this version. Candidates without two reciprocal anchors remain unresolved. Raw forward/reciprocal PAFs and individual candidate decisions are retained. No new alternate target pairs are called purely from anchor evidence. Corresponding human homologous-core boundaries would require projecting the PAF alignment; full human arm coordinates are not presented as those core boundaries.

## P014: native IR exists, but copy identity is separate

The completed native scan finds one matched chimpanzee IR (D8736000_LINE35): native arm lengths 6,026 and 6,013 bp; native spacer **8,736,699 bp**, versus 8,736,716 bp between the mapped cores. This confirms the target inverted repeat exists at the internal location. However the external bracket spans 30.70 Mb and the distal core is 21.95 Mb inside its anchor. Neither the core gap nor this native spacer is evidence of contraction unless independent local anchors identify the distal copy as orthologous. No direction of change is inferred.

## Reproduction and status

Stage scripts, the same sample, saved PAFs and split output tables on Vista scratch. In the experiment root run `python3 scripts/copy_orthology.py` in the bounded batch job; it invokes the existing mapper and writes copy_validation/. Retrieve its compact tables and PAFs under validation/copy_orthology/, then run `python3 scripts/summarize_copy.py` locally. Native geometry comes from completed job 1143836. Existing synthetic fixtures and split-chain tests passed. Vista job 1145505 runs only the targeted controls and same 90 comparisons; the run completed successfully in 3m43s.

## Completed controls and 90-comparison results

| Endpoint | Prior split-flank run | Local reciprocal copy check |
|---|---:|---:|
| Comparisons | 90 | 90 |
| Broad candidate region | 44 | 44 |
| Left copy independently supported | Not assessed | 36 |
| Right copy independently supported | Not assessed | 27 |
| Two distinct local copies supported | Not assessed | 21 |
| Inverted pair accepted for the respective validation tier | 14 | 8 |
| Direct | 0 | 0 |
| Multicopy | 2 | 2 |
| Unresolved architecture | 74 | 80 |
| Supported loss | 0 | 0 |

The broad-tier 39 high-confidence flanks are not interchangeable with locally reciprocal copy support. Twenty-one of 90 comparisons (23.3%) have two independently supported local copies, affecting seven of 15 human loci in at least one species. Only eight of the prior 14 positive comparisons (57.1%) match the locally supported copies and have validated inverted homology. Nine comparisons show inverted sequence evidence without the final copy-supported call; six are prior accepted comparisons and three already lacked sufficient distant reciprocal support. Unresolved also includes cases with supported local copies but no qualifying sequence pair. The new evidence is in validation/copy_orthology/summary.tsv, geometry_and_transitions.tsv and candidate_evidence.tsv.

Among the seven loci with both copies supported in at least one species, medians are 1,569 bp minimum arm, 47.8 Mb spacer and 85.41% human arm identity. For the eight others: 3,592 bp, 2.10 Mb and 85.40%. These small, correlated groups are descriptive; the result does not establish a spacer effect or substrate effect. No harmonized repeat complexity measure was applied.

C034 has inverted sequence evidence in all six nonhumans, but none pass this local two-anchor test for both copies. In siamang the 2 kb outer-left anchor covers 59.6% and falls below the 65% single-hit cutoff; the longer outer flank is split. Near the internal boundaries, the 10 kb probes can include sequence from the other arm because the human spacer is only 4,674 bp. Some internal hits have opposite strand or weak/ambiguous placement. The failure of this fixed-window approach therefore is not evidence against the sequence pair and does not independently overturn the prior broad syntenic support. Locus-specific short non-arm anchors and split local anchor validation are needed. C022 and C187 did not receive a new orthologous-pair or loss call.

P014 has reciprocal support for the proximal chimpanzee copy at both scales, but no passing two-anchor assignment for the distal copy. Many other high-identity right-arm matches lie outside the broad bracket. The native internal pair is real but the shorter gap is **not established as orthologous remodeling**.

## Recommendation: revise the study design

Do not scale this protocol to 200 loci yet. Increasing n would estimate this pipeline's missingness more precisely, but it would not remove ascertainment bias or fix correspondence at duplicated copies. A cohort explicitly ascertained for callable, reciprocally syntenic arms could support a **conditional** conservation analysis; it cannot estimate conservation for all human IRs. A targeted study can make strong statements about selected architectures but cannot give a population proportion. A whole-genome alignment or graph framework with local reciprocal neighborhoods and repeat-aware unique sequence is preferable for broader inference; rearranged and multicopy cases would still need uncertainty labels.

This run uses retained genome-wide arm alignments and checks locally anchored alternatives, not an exhaustive local assembly search. It does not adjudicate every competing broad interval through a dedicated reciprocal interval reconstruction or directly validate newly proposed pair geometries. Exact human homologous-core boundaries and target native coordinates were not reconstructed; the native scan supplies geometry and call identifiers only where the core overlap criterion was met. Do not treat these omissions as biological absences. The 200-locus pilot was not launched.
