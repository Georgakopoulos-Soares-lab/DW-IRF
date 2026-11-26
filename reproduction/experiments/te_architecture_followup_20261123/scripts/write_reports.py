"""Write scientific reports from frozen numerical outputs, without editing manuscript prose."""
import csv,gzip,hashlib,json,platform
from pathlib import Path
import numpy as np
import pandas as pd
from common import EXP,OLD,GEOM,ROOT,LABELS,SIZES

def read(name):return pd.read_csv(EXP/f'results/{name}.tsv',sep='\t')
def markdown(frame):
    def value(x):
        if isinstance(x,(float,np.floating)):
            if pd.isna(x):return 'NA'
            return f'{x:,.0f}' if x.is_integer() else f'{x:,.4g}'
        if isinstance(x,(int,np.integer)):return f'{x:,}'
        return str(x).replace('|',' / ')
    return '\n'.join(['| '+' | '.join(frame.columns)+' |','| '+' | '.join(['---']*len(frame.columns))+' |']+['| '+' | '.join(value(x) for x in row)+' |' for row in frame.itertuples(index=False,name=None)])

a=read('alu_length_identity_stratification');main=a.query("universe=='all_primary' and label=='Alu' and cohort in ['≥200','200–399','400–999','≥1000']")
main=main[['catalogue','cohort','pairs','distinct_arm_intervals','arm_bp','overlap_bp','arm_fraction_alu','enrichment','chromosome_ci_low','chromosome_ci_high']]
support=read('alu_pair_support');audit=read('fernandez_luna_catalogue_audit');effect=read('alu_within_catalogue_length_effect').iloc[0]
identity=a.query("universe=='all_primary' and label=='Alu' and cohort.str.contains('identity')",engine='python')[['cohort','pairs','arm_fraction_alu','enrichment']]
seq=read('alu_sequence_validation');seq_summary=read('alu_sequence_validation_summary')
report=f'''# Alu arm-length threshold follow-up

## Result

Using the same unique-genomic-base definition and existing CHM13 RepeatMasker fragments, Alu changes from enrichment at **1.9669×** in the external ≥200-bp catalogue to depletion at **0.5440×** after requiring both external arms to span ≥1 kb. The ≥200/≥1-kb enrichment ratio is **{effect.ratio:.3f}** with a paired chromosome-bootstrap interval **{effect.ratio_ci_low:.3f}–{effect.ratio_ci_high:.3f}**. The 200–399-bp class has **7.2449×** enrichment and **72.64%** Alu occupancy of its unique arm union. DW-IRF ≥1-kb arms reproduce **0.357091×** Alu enrichment exactly.

The ≥1-kb restriction has a large effect within the external catalogue. Its 0.544× result remains different from DW-IRF's 0.357×. Identity, repeat consolidation, masking and detection settings also differ. A comparison of the external full catalogue against DW-IRF cannot isolate the length filter.

## Comparable definitions

All primary calculations use chr1–22/X/Y, totaling {sum(SIZES.values()):,} bp. The genomic Alu denominator is 312,559,965 unique annotated bases. Each retained pair contributes two separate arm intervals. Spacers are excluded. Intervals are merged within each cohort before intersection with the Alu union. The enrichment is `(Alu-overlapping arm bp / genomic Alu bp) / (unique arm bp / genomic bp)`. Subfamily clades are unioned separately. Alu-family labels outside J/S/Y remain in the overall Alu denominator.

Pair eligibility uses the shorter of the two coordinate-derived arm spans. The primary external frame removes 232 exact paired-coordinate duplicates and retains 627,559 distinct pairs. It does not apply the project's locus80 collapse to the external catalogue. Different length and identity strata can overlap the same genomic bases, so their union sizes cannot be summed as disjoint coverage.

{markdown(main)}

Whiskers in figures A and B are 95% percentile intervals from 2,000 whole-chromosome bootstrap draws. The within-external length-effect interval uses 5,000 paired chromosome draws, with both cohorts recomputed under the same draw. These describe chromosome-to-chromosome variation conditional on the catalogue and annotation. They do not estimate uncertainty in every repeat boundary or identify independent formation events.

## Reconstruction and discrepancies

{markdown(audit)}

The source contains exactly the published 627,791 pairs, opposite strands, valid primary chromosome bounds and a median first-arm length of 520 bp. Seven rows have discordant recorded versus coordinate-derived lengths. Several starts were rounded to scientific notation. Excluding all seven changes full-catalogue Alu enrichment from 1.966935× to **1.966921×**.

The paper's 395,079 below-1-kb count differs from 395,333 based on the current file's first reported arm and 396,789 using the shorter coordinate-derived arm before deduplication. These are different definitions as well as a residual source-summary discrepancy. The corrected inclusive-coordinate arm union is 366,020,460 bp. Keeping source starts uncorrected gives 365,726,920 bp, close to the published 365,728,379 bp, with **1,459 bp still unreconciled**. The inclusive-to-half-open conversion explains most of the coverage difference. The published browser exporter writes inclusive starts directly. The current paired text file is preserved without forcing agreement.

The source job example requests LASTZ 1.04.15 while the paper states 1.04.22. It also explicitly soft-masks satellite coordinates. The saved example establishes an implementation/documentation difference, not which executable produced every released row. The published consolidation procedure and its R source were inspected; the final table supplies consolidated spans and identity, without per-pair CIGARs.

Y-exclusion retains the conclusion. External ≥200 and ≥1-kb enrichments are 1.9880× and 0.5407× without Y, and 2.0112× and 0.5588× on autosomes. Exact identity of the authors' original Y FASTA to the local hs1 Y cannot be certified from the released table alone.

## Identity and spacer sensitivities

{markdown(identity)}

Short 200–399-bp arms are enriched in both identity strata, **7.523× at 80–<90%** and **2.717× at ≥90%**. The corresponding ≥1-kb values are **0.289×** and **0.709×**, both depleted. For spacer ≥10 kb, the short class remains enriched at **7.315×** and the ≥1-kb class remains depleted at **0.541×**. These findings support a length-associated ascertainment effect that persists within identity strata. Identity remains a separate influence. All spacer and joint length/identity cells are in `results/alu_length_identity_stratification.tsv`.

## Paired Alu evidence

{markdown(support)}

`any_arm_alu` includes one or both arms. `exactly_one_arm_alu` excludes pairs with both arms overlapping. `both_arms_alu` requires positive overlap in each arm. Compatibility additionally requires exact same-subfamily annotations, opposite strands and distinct annotation copies. Majority compatibility requires an individual contiguous candidate tract to cover at least 50% of each arm. These coordinate categories are nested and are not interchangeable with aligned-sequence attribution.

We sampled up to 20 pairs per Alu clade × identity stratum from short, majority-compatible candidates, excluding the seven coordinate-discordant records. All **{len(seq)}/{len(seq)}** passed a full-span inverted global alignment with ≥80% identity and had at least 50% of paired alignment columns annotated as the same Alu subfamily on both sides. Each arm is ≥200 bp. Actual identities, CIGARs, coordinate ranges and sequence hashes are retained. This sample includes 118 J/S/Y pairs and one FRAM-labelled Alu-family pair.

{markdown(seq_summary)}

Wilson intervals apply separately to the simple random sample within each stated stratum. All-pass outcomes have lower bounds below one. This conditional validation supports genuine Alu-derived homology among the selected short candidates. It does not estimate the validated fraction among every short external pair or among all pairs with any Alu overlap.

## Files and manuscript implications

- Figures `figures/A_alu_catalogue_comparison.*`, `B_alu_arm_length.*`, and `B_supplement_alu_identity.*` have PDF, 320-dpi PNG and numerical source exports.
- The paired source and checksums, coordinate exceptions and duplicates, enrichment tables, per-chromosome components, pair-support counts and bounded sequence results are retained.
- The manuscript can describe depletion among the retained ≥1-kb DW-IRF arms and a strong dependence of Alu representation on repeat length. A general claim that Alu is depleted among inverted homology of all lengths would need qualification.
'''
(EXP/'ALU_THRESHOLD_REPORT.md').write_text(report)

lengths=read('l1_subfamily_arm_lengths');occ=read('l1_arm_occupancy').set_index('subfamily')
contribution=read('l1_subfamily_contribution').set_index('subfamily')
length_table=lengths[lengths.category=='any_overlap'].set_index('subfamily').reindex(LABELS)[['arm_occurrences','distinct_coordinate_arms','median_length','p90_length','max_length']]
length_table=length_table.join(occ[['median_focal_fraction','single_copy_majority_fraction']]).join(contribution[['unique_associated_arm_bp','focal_fraction_of_associated_union']]).reset_index()
classes=read('l1_sequence_class_summary');sequence=read('l1_full_arm_sequence_validation');proxies=read('l1_pair_overlap_proxy_summary')
cum=read('l1_cumulative_contribution');multilabel=read('l1_multilabel_coverage');trend=read('l1_proxy_age_trend').iloc[0]
recon_path=EXP/'results/l1_saved_pair_reconciliation.tsv'
recon=pd.read_csv(recon_path,sep='\t') if recon_path.exists() and recon_path.stat().st_size else pd.DataFrame()
old_pair=pd.read_csv(OLD/'results/paired_te_ir_results.tsv',sep='\t').query("family=='LINE/L1' and spacer_set=='gap_ge_10kb' and both_arm_minimum==0.5")
report=f'''# L1 full-arm architecture follow-up

## Cohorts, units and measurements

The same 15 L1 labels and ordinal age ordering are reused. No L1PA9 record is imputed and no new absolute ages are introduced. The 12,153,448 existing locus80 representative pairs come from 12,883,974 retained DW-IRF calls. Exact fragment queries identify **10,679,389** representative loci with any overlap with at least one of these labels. Their nonexclusive associations yield **19,119,377 pair × label rows** and **20,499,125 arm × label rows**. A left arm and a right arm are separate observations. One arm has at most one row per focal label, even if many copies of that label intersect it.

`l1_subfamily_arm_lengths.parquet` stores the full per-arm measurements and original representative IDs. Exact coordinate arms are counted separately from arm occurrences. `l1_pair_occupancy.parquet` preserves both-arm geometry and fractions. `l1_all_copy_metrics.parquet`, keyed by chromosome/start/end, supplies all-L1 copy counts and longest-copy/tract/contiguous metrics. The main per-arm `n_copies`, `max_copy_bp`, `max_tract_bp` and `max_contiguous_bp` refer to the focal subfamily. `all_l1_bp` is the union of every L1 label, including labels outside the 15 studied lineages.

Substantial overlap means ≥50% focal occupancy, with 25% and 75% sensitivities. Dominance requires that threshold and the largest unique-base contribution among all identifiable RepeatMasker labels in the arm. Ties are allowed. These are coordinate-composition definitions. Paired focal compatibility additionally requires opposite annotated orientations and the focal threshold in both arms. Exact annotation blocks are unioned; unannotated gaps within joined records are excluded.

The saved greedy locus80 representatives reduce duplicate pair geometries. Different representatives still share copies, arms and genomic bases. Arm occurrence counts and cluster-weighted proxies cannot be treated as independent insertions or formation events. Cluster-weighted counts extrapolate a representative's annotation to its original cluster and are explicitly labelled proxies. Annotation overlaps were remeasured for every representative; individual members of collapsed clusters were not separately reannotated.

## Arm distributions and occupancy

{markdown(length_table)}

Full arms associated with L1HS have median **1,877 bp**; L1PA2 has **1,842 bp** and L1PA16 **1,477 bp**. Counts of arms ≥10 kb are generally tiny, despite occasional very large maxima. A single focal copy covers ≥50% of **93.60%** of L1HS-associated arms and **98.10%** of L1PA2-associated arms, versus **28.86%** for L1PA16. The median focal occupancy is 100% for the first 14 labels and **0.370%** for L1PA16. This describes the selected arm occurrences and their reused genomic copies. Alignment-supported sampled-arm distributions are separately labelled in `l1_sampled_alignment_arm_lengths.tsv` and the combined length summary, including focal paired columns ≥1 kb and any-L1-dominated aligned cores. Their sample counts are not expanded into population arm distributions.

Across all L1 labels, median intersecting copy count is one for every focal group except L1PA16, which has median two. Focal-family copy counts and all-L1 copy counts are separate. Collective-only majority, longest tract and contiguous coverage metrics distinguish one substantial copy from several fragments. Full quantiles and ≥2/5/10/50/100-kb fractions are in `l1_subfamily_arm_lengths.tsv`; SD/context and spacer sensitivities are in `l1_sensitivity_results.tsv`.

## Cumulative contribution and nonexclusive coverage

The unique associated-arm union across the 15 labels occupies **{int(multilabel.any_label_associated_bp.sum()):,} bp**, or **{multilabel.any_label_associated_bp.sum()/474577610:.2%}** of the original global arm mask. **{int(multilabel.multi_label_associated_bp.sum()):,} bp** lies in arms associated with at least two labels. These bases are explicitly retained as multiple-label coverage.

For L1HS, 709,473 arm occurrences sum to **1.731 billion bp**, but their unique associated-arm union is only **8.230 Mb**. Of that union **3.740 Mb (45.45%)** is actually L1HS sequence. L1PA4's associated union is **48.401 Mb**, of which **17.675 Mb (36.52%)** is focal sequence. L1PA16's associated union is **28.023 Mb**, with **1.848 Mb (6.59%)** focal occupancy. Labelling an entire associated arm as L1-derived would substantially overstate unique L1 sequence.

For L1HS, arms up to 5 kb comprise **89.79% of occurrences**, **76.49% of summed lengths**, but only **54.37% of unique associated bases**. The corresponding unique-base fractions are **40.16% for L1PA4** and **8.35% for L1PA16**. Numerous short, repeatedly used arms dominate occurrence counts, while comparatively few longer arms can add substantial unique genomic coverage. Cumulative unique coverage is recomputed as a union at every threshold; it is not the sum of interval lengths.

## Both-arm and aligned-substrate evidence

There are **1,324,409** representative pairs where one exact focal subfamily occupies ≥50% of both arms with opposite-copy annotations; **1,324,202** have spacer ≥10 kb. The remaining primary-assigned loci comprise 3,787 mixed-focal-overlap cases and 9,351,193 limited/one-sided-focal cases. The latter may still contain substantial L1 from a *different* subfamily in the other arm.

For sampled pair classification, each locus receives one primary focal label by descending minimum two-arm focal fraction, then total focal bp, then label. This avoids duplicate locus entries in the sequence sample. We sampled eight loci per focal label × coordinate-overlap class, yielding 144 recent-group and 216 older-group loci. Sampling probabilities and frame sizes are saved.

Full-arm minimap2 alignments require inverted orientation, ≥1 kb spanned on each side, ≥80% identity, and ≥50% coverage of both full arms. Competing near-best placements would remain unresolved. From the alignment CIGAR, we count columns where both positions are annotated as L1. At least 50% of paired alignment columns gives **L1-dominated aligned homology**; 10–<50% gives mixed; <10% gives incidental. Unsatisfactory alignments remain unresolved. Focal same-subfamily correspondence is saved separately from any-L1 correspondence, because two different L1 subfamily labels can still supply an L1-derived match. This distinction prevents a different-subfamily partner from being incorrectly called incidental L1.

{markdown(classes[['age_group','sequence_substrate_class','sampled','observed_count','design_weighted_fraction','design_ci_low','design_ci_high']])}

The raw sampled L1-dominated counts are **129/144 recent** and **87/216 older**. The sampling audit independently reproduces every frame count, selected ID and weight. Inverse sampling weights give **92.86% recent** and **79.57% older**, for pipeline-validated outcomes among focal-assigned catalogue representatives. Corrected conservative 95% bounds are **73.99–100.00%** and **54.76–100.00%**, conditional on uniform pseudorandom selection within strata. Kish effective sample sizes are **51.79** and **29.97**. The older L1PA7 limited/one-sided stratum represents 46.34% of its frame but has only eight sampled records. The original chromosome-bootstrap intervals are retained as historical geographic diagnostics and are superseded for design-based inference. The audit and original versions are in `reports/L1_SAMPLING_WEIGHT_AUDIT.md` and `reports/pre_sampling_audit_20261123/`.

The weighted difference is **13.29 percentage points**, with a conservative 95% bound **−17.88 to 44.46 points**. Unresolved alignments account for almost the entire observed gap. A higher true biological L1-dominance frequency in younger loci is therefore not established by this validation comparison.

Of the 360 attempts, 263 have adequate full-arm inverted alignments, 95 lack a qualifying alignment, and two fail the half-arm coverage rule. Missing validation is unresolved, rather than evidence that L1 homology is absent. All 360 outcomes, CIGARs/PAFs and sequence hashes are retained. An explicit 100-kb per-arm resource ceiling is implemented; no sampled locus exceeded it in this run.

The earlier targeted sample was reused as separate conditional evidence. Its 150 recent and 84 older sequence-supported loci also have L1 alignment spans covering ≥50% of both full arms. That sample was selected for TE-dominated same-label geometry and cannot estimate the frequency across every L1-associated locus.

## Age, SD and other sensitivities

Within the pooled coordinate-majority opposite-copy arm mask, focal-label representation retains a strong age-rank association, **rho = {trend.spearman_age_vs_enrichment:.4f}**, with a 95% chromosome-bootstrap interval **{trend.chromosome_ci_low:.3f} to {trend.chromosome_ci_high:.3f}**. This is a coordinate-based sensitivity conditional on the catalogue. Whole-catalogue enrichment specifically restricted to alignment-confirmed L1-dominated homology remains **unestimated** because genome-wide alignment paths are unavailable and only 360 loci were fully validated. Constructing a weighted union from a sparse sequence sample would not recover exact genomic-base enrichment.

For primary coordinate-majority loci, **11.15%** have at least one IR arm overlapping SEDEF SD blocks. Sequence-supported dominance also occurs outside SD: **114/118 recent** and **74/161 older** sampled no-SD loci are L1-dominated; the corresponding any-SD counts are **15/26** and **13/55**. These are stratified-sample counts, not independent case-control tests. They show that the validated signal is observed outside the SD annotation. L1 elements inside a duplicated block may still be inherited components of that block.

For unique focal sequence in the original all-retained arm union, existing SD partitions give **277,598/3,740,980 bp (7.42%)** inside SD for L1HS, **2,110,033/17,675,340 bp (11.94%)** for L1PA4, and **423,762/1,847,887 bp (22.93%)** for L1PA16. All 15 labels are in `l1_segmental_duplication_contribution.tsv`. This reuses the original whole-catalogue base partition, with its frame explicitly separated from representative-arm occurrence statistics.

Sensitivity outputs cover spacer ≥10 kb, ≥100 kb and ≥1 Mb; autosomes and sex chromosomes; no CenSat; SD/non-SD; identity below/above 90%; arm lengths below/above 10 kb; and 25/50/75% occupancy. Pair-level sequence classifications use corresponding attribution cutoffs. Native DW-IRF identity and minimap2 identity remain separately labelled measurements.

## Reconciliation and limits

The earlier **1,633,479** count reproduces exactly when the saved primary `Same-subfamily TE-dominated` class filter is included. The old `paired_te_ir_results.tsv` sums to **{int(old_pair.n_loci.sum()):,}** across the same 15 labels because that table includes the broader joined-span majority cohort. Requiring its opposite-orientation tag gives **1,578,702**. `l1_saved_pair_reconciliation.tsv` independently rereads all original representative inputs and reproduces all three counts. The new **1,324,202** count uses exact annotation fragments and opposite-compatible copies. Excluding joined-span gaps and changing compatibility criteria changes the measurement; these counts are not interchangeable.

{markdown(recon.sum(numeric_only=True).rename('count').reset_index().rename(columns={'index':'saved-source criterion'})) if len(recon) else 'The saved-source reread must finish before this reconciliation is considered complete.'}

Each alignment-confirmed class applies to its sampled loci. The complete population table `l1_paired_substrate_classes.tsv` explicitly keeps unsampled loci unresolved and includes observed sampled classifications. It does not label the whole catalogue sequence-confirmed. The weighted Figure F is a sample-based estimate. Evidence of an L1-derived aligned core cannot date the IR, identify an initiating insertion, demonstrate a formation event or exclude a larger duplicated substrate.

## Files and figures

Figures C–F show arm lengths, cumulative contributions, focal occupancy and weighted sampled sequence classes. PDFs, 320-dpi PNGs and plotting tables are in `figures/`. Full measured arm and pair rows are compressed in Parquet; compact summary TSVs contain all stated quantiles, thresholds and sensitivities. Coordinates use zero-based half-open intervals after explicit conversion.
'''
(EXP/'L1_ARM_ARCHITECTURE_REPORT.md').write_text(report)

integrated=f'''# TE architecture follow-up results

Completed locally on 23 November 2026 in `experiments/te_architecture_followup_20261123/`.

## Alu

The independent published inverted-repeat catalogue gives **1.967×** genomic-base Alu enrichment for arms ≥200 bp, **7.245×** for 200–399-bp arms and **0.544×** for arms ≥1 kb. DW-IRF ≥1-kb arms reproduce **0.357×**. The within-external ≥200/≥1-kb ratio is **3.615 [2.942–4.761]**, using paired chromosome bootstrap. Short-pair enrichment persists in both identity strata and outside short-spacer pairs. All **119/119** sampled short, majority-compatible Alu candidates pass direct inverted full-span sequence validation. This conditional sample does not validate all short calls.

The ≥1-kb filter materially affects Alu representation. Method differences remain at the same length cutoff. The result supports qualifying the original depletion statement by arm length and catalogue. It does not attribute the entire between-catalogue difference to the threshold.

## L1

Exact-fragment queries cover **20,499,125 arm × subfamily occurrences** across **10,679,389 associated locus80 representatives**. Most studied subfamilies have short, highly focal-L1-covered arms. L1PA16 has much lower focal occupancy. Unique associated coverage is **187.435 Mb**, with **59.198 Mb** shared among labels. Count-weighted and unique-base-weighted descriptions differ sharply.

Full-arm alignments identify L1-dominated cores in **129/144 recent-group** and **87/216 older-group** sampled loci. The sampling audit reproduces the design-weighted points **92.86%** and **79.57%**, with Kish effective sample sizes **51.79** and **29.97**. Corrected conservative 95% bounds for the pipeline-validated fractions are **73.99–100%** and **54.76–100%**. The weighted recent-minus-older difference is **13.29 points [−17.88,44.46]**. Most of the gap reflects unresolved validation outcomes, so the biological age contrast remains unestablished. Family-level L1 correspondence and exact focal-subfamily correspondence are reported separately.

A coordinate-majority paired mask retains an age association of **rho = {trend.spearman_age_vs_enrichment:.4f}**. Alignment-confirmed whole-genome enrichment remains unestimated. L1 dominance supports a sequence-substrate description and cannot establish causation or date IR formation.

## Validation and remaining limits

`results/validation_checks.tsv` records 22 successful numerical/interval checks, including independent old-copy-mask checks for 1,000 external pairs and 240 DW-IRF arms. Original DW-IRF Alu enrichment is reproduced exactly. The external source has 232 duplicate paired coordinates and seven length-coordinate discrepancies. Its historical below-1-kb and arm-coverage summaries have small residual disagreements, documented in the audit rather than forced into agreement. Original job examples and paper also name different LASTZ versions. The original exact Y reference checksum is unavailable; Y-excluded sensitivities agree.

Genome-wide DW-IRF alignment paths are unavailable. The complete per-pair sequence classification therefore keeps unsampled loci unresolved. Sampled alignments and coordinate-based proxies are distinguished throughout. Shared arms and overlapping loci limit independent replication. Chromosome bootstrap intervals do not make subfamily lineages independent evolutionary replicates.

## Deliverables and compute

The statistical follow-up is documented in `reports/L1_SAMPLING_WEIGHT_AUDIT.md`. Original Figure F, summary tables, reports and code are preserved under `reports/pre_sampling_audit_20261123/`. Eleven new regression tests cover weight reconstruction, sampled units and corrected uncertainty. The corrected Figure F is a conditional catalogue validation summary, preferably supplementary.

- `DATA_AUDIT.md`, `ALU_THRESHOLD_REPORT.md`, `L1_ARM_ARCHITECTURE_REPORT.md`, this report and `README.md` document sources, results and reproduction.
- Figures A–F and the identity supplement include PDF, 320-dpi PNG and source TSV exports. `reports/FIGURE_LEGENDS.md` defines every graphical quantity.
- Machine results include the external audit, enrichment/stratification, Alu pair/sequence support, per-arm lengths and occupancy, cumulative unique coverage, complete unresolved-aware pair classes and sensitivities.
- Processing used the local machine, streamed compiled interval queries, DuckDB queries capped at 1–2 GB and at most two simultaneous stages. Peak observed working disk was approximately 5.4 GiB before cleanup. External transfers were about 70 MB of processed data plus a 13.7-MB dependency wheel and small source metadata. Existing sequence and annotations were reused. Final storage is recorded in `config/run_metadata.json` after cleanup.

Recommended Results changes are to specify the long-arm scope of Alu depletion, report the within-catalogue length effect, distinguish focal annotation occupancy from verified L1 homology, and show both occurrence and unique-base contributions. Existing manuscript text has been left for the requested later revision.
'''
(EXP/'REPORT.md').write_text(integrated)

legends='''# Figure legends

## Figure A. Alu representation depends on catalogue and minimum arm length

Genomic-base Alu enrichment in the Fernández-Luna catalogue with both coordinate-derived arms ≥200 bp or ≥1 kb, and the original DW-IRF ≥1-kb arm mask. Panel a shows the Alu-family union, and panel b shows AluJ, AluS and AluY unions separately. Enrichment equals the fraction of genomic Alu bases in the merged arm union divided by the fraction of primary genomic bases in that union. All primary calculations use chr1–22/X/Y and the same existing RepeatMasker fragments. Dashed lines indicate 1×. Whiskers show 95% percentile intervals from 2,000 whole-chromosome bootstrap resamples, with all denominators recomputed together. External exact-coordinate duplicates were removed. Method and identity criteria differ between catalogues.

## Figure B. Short inverted-repeat arms are enriched for Alu sequence

The external catalogue is partitioned by the shorter coordinate-derived arm into 200–399 bp, 400–999 bp and ≥1 kb. Bars show Alu genomic-base enrichment using a separate merged arm union for each cohort and a common genomic background. Counts give distinct paired-coordinate records and union coverage in Mb. Cohort unions may overlap each other. Whiskers are 95% chromosome-bootstrap intervals and the dashed line marks 1×. The identity supplement splits each length cohort by reported identity of 80–<90% or ≥90% and uses the same denominators and bootstrap definition.

## Figure C. Full IR-arm length distributions among focal L1 associations

Distribution of complete DW-IRF arm lengths, ordered by the same 15 subfamily age labels. Panel a includes any exact-fragment focal overlap. Panel b requires focal coverage ≥50% of the arm and at least the largest identifiable repeat-label contribution. Each arm occurrence in a retained locus80 representative is one observation; left and right arms are separate. Boxes show 25th–75th percentiles, center lines show medians and whiskers show 10th–90th percentiles. The length axis is logarithmic. Full maxima and long-arm fractions are reported in the source tables. Different loci can share an arm or copy, and these descriptive distributions do not assume independent formation events.

## Figure D. Arm counts and genomic coverage give different cumulative contributions

Each cell gives the cumulative fraction after retaining focal-associated arms up to the stated full length. Panels show arm occurrences, summed full-arm lengths with multiplicity, and unique genomic associated-arm coverage. The final panel recomputes a genomic union at each cutoff. Values are normalized separately within each subfamily. Associated-arm coverage includes sequence outside the focal annotation. Subfamily masks can overlap, and rows must not be summed as exclusive contributions.

## Figure E. Fraction of each arm occupied by its focal L1 subfamily

Stacked bars show the distribution of per-arm focal annotation coverage among arms with any focal overlap. Each color gives a coverage bin, and each row sums to 100% of its arm occurrences. Coverage uses unique RepeatMasker fragment bases divided by full arm length. Multiple annotation copies of the same focal label are merged within the arm. This is coordinate occupancy; aligned sequence correspondence is tested separately in Figure F.

## Figure F. L1-derived homology in a stratified full-arm sequence sample

Sampling-weighted validation outcomes among catalogued locus80 representative pairs, grouped by each record's assigned focal L1 subfamily. Eight pairs per subfamily × coordinate-overlap stratum yield 144 recent and 216 older records, representing frames of 8,415,272 and 2,264,117 records. Weights are reconstructed as population stratum N divided by sampled n. Adequate inverted alignments span ≥1 kb on each side, have ≥80% identity and cover ≥50% of both full arms. Paired alignment columns annotated as any L1 on both sides define validated L1-dominated (≥50%), mixed (10–<50%) or incidental (<10%) outcomes. L1 labels can differ between arms. Unresolved cases remain in the denominator and are displayed separately. Black intervals show conservative 95% bounded-outcome design bounds under nominal independent uniform sampling without replacement within strata. Kish ESS is 51.79 recent and 29.97 older. Raw counts, ESS and represented N are annotated. These are catalogue-record validation fractions; the age-group contrast is not established, and its observed difference is largely associated with unresolved alignments. Physical-locus prevalence and causal IR formation are not inferred.
'''
(EXP/'reports/FIGURE_LEGENDS.md').write_text(legends)
