#!/usr/bin/env python3
"""Build curated case-study rankings from completed, auditable analysis tables."""
import csv, json
from collections import Counter
from pathlib import Path

P = Path(__file__).resolve().parent
ROOT = P.parents[1]
read = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def write(name, rows):
    with (P / name).open('w') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader(); w.writerows(rows)

SP = ['chimpanzee','bonobo','gorilla','sumatran_orangutan','bornean_orangutan','siamang']
NAMES = ['Chimpanzee','Bonobo','Gorilla','Sumatran orangutan','Bornean orangutan','Siamang']
H = {f'C{i:03d}': r for i,r in enumerate(read(P/'human_all_paired_ir_loci.tsv'),1)}
W = {s:{r['candidate_id']:r for r in read(P/f'{s}.orthology_windows.tsv')} for s in SP}
CALLS = {s:read(P/f'{s}.candidate_ir_calls.tsv') for s in SP}
BEST = {s:{r['candidate_id']:r for r in CALLS[s] if r['rank_within_window']=='1'} for s in SP}
TCGA = {r['ir_id']:r for r in read(P/'tcga_paired_bnd_support.tsv')}
PAIRS = {s:read(P/f'{s}.homologous_pair_validation.tsv') for s in SP}
QUALITY = {s:{r['candidate_id']:r for name in [f'{s}.sequence_quality.tsv',f'{s}.extra.sequence_quality.tsv'] for r in read(P/name)} for s in SP}
BROAD = ['C022','C034','C187','C173','C004','C047','C166','C019','C041','C193']
STRICT = ['C022','C034','C047','C004','C019','C041','C044','C005','C001','C006']

# These are editorial case-study rankings after architectural review, not a
# numerical score and not independent-locus or independent-event counts.
CURATED = {
'C022': ('TRIM43/TRIM43B, GPAT2, FAHD2A',
 'Observed IR in human/Pan; validated direct homologous copies in gorilla; mixed direct/inverted copies in Sumatran orangutan and inverted copies in Bornean orangutan.',
 'Copy orientation and spacing changed during ape evolution. Exact ancestral state, number of changes, and mechanism remain unresolved.',
 'Best combined size, high identity, human support in both pools, and sequence-validated orientation contrast. Gorilla orthology is moderate; the locus is multicopy and siamang paired architecture is unresolved.'),
'C034': ('SNX6; overlapping LOC transcripts',
 'Homologous IR in all seven assemblies; Pan arms ~11.1-11.2 kb with 113/134 bp spacers, versus human ~7.2 kb arms and 4,674 bp spacer.',
 'Conserved IR with lineage-dependent arm and spacer remodeling; Pan spacer contraction is a hypothesis requiring ancestral reconstruction.',
 'Cleanest complete seven-species architecture and FLAG-DEN human support. Reported human cuts lie only 2-8/7-9 bp inside outer arm edges, so junction mechanism is unresolved. Outgroup flank orthology is moderate.'),
'C187': ('ARHGEF35, ARHGEF5; OR2A1 in spacer',
 'Human has a 10.7 kb IR; each of six nonhuman assemblies has one essentially full-length human-arm-like block, with no supported equivalent two-arm IR.',
 'Candidate human-lineage gain of inverted duplicated architecture or rearrangement; not proof of a species-fixed gain or complete absence of more diverged copies.',
 'Strongest human-versus-six-outgroups architectural contrast. Only eight human carriers, none both-confident; all ALNTRUNC. Siamang orthology is moderate.'),
'C173': ('Intergenic; RepeatMasker covers both arms',
 'Human/chimp/gorilla have ~6.1 kb IRs with ~16.4 kb spacers; bonobo has one full homologous block. Outgroups lack a supported equivalent IR, with incomplete arm homology.',
 'Candidate bonobo arm loss/divergence or lineage-specific duplication/rearrangement. An African-ape gain followed by bonobo loss is only one possible reconstruction.',
 'All six flank orthology inferences are strong; interpretable Pan contrast and 28 human carriers. No strict human support, all ALNTRUNC; outgroup absence is not established.'),
'C004': ('Intergenic LINE/L1 arms',
 'Human/Pan/gorilla have ~6 kb IRs and ~6.3 kb spacers; no equivalent human-arm-supported large IR in the three outgroups.',
 'Candidate African-ape IR gain/expansion; ancestral absence is unproven. Small outgroup direct alignments are not established counterparts.',
 '122 human carriers, 121 both-confident, and strong flanks in all six species. Repeat-rich ALNTRUNC calls and incomplete outgroup homology limit gain/polarity claims.'),
'C047': ('LIMS3/LIMS4, RANBP2, RGPD5/6; NPHP1 spacer',
 'Human has ~194 kb IR arms; smaller local IRs in five great-ape outgroups are not supported as counterparts. Siamang flanks are not collinear.',
 'Candidate human expansion/gain/reorganization of a large duplicated region; precise ancestral modules and siamang rearrangement remain unresolved.',
 'Very large high-identity human IR, 25 carriers including six strict, and generic tumor BND support. Complex orthology makes it a less clean first paper figure.'),
'C166': ('LINC00395; LOC transcripts',
 'Human/Pan/gorilla have ~10 kb homologous IRs; gorilla spacer is 112 kb versus human 31.6 kb and Pan ~28-29 kb. Outgroup local IRs lack human-arm support.',
 'Clear spacer remodeling within African apes; African-ape IR gain/expansion is provisional because outgroup counterpart architecture is unresolved.',
 '49 broad human carriers and substantial identity, but none strict and all ALNTRUNC. Good broader-only alternative; siamang flank inference is moderate.'),
'C019': ('HECTD2/HECTD2-AS1',
 'Homologous IR in all seven assemblies; human/Pan/gorilla ~5.5 kb arms, orangutans ~2.7-2.8 kb, siamang ~4.4 kb, with variable spacers.',
 'Arm expansion/contraction of a conserved homologous IR; polarity is not uniquely resolved.',
 '61 carriers, all both-confident, with FLAG-DEN support and all-species comparison. Smaller arms and lower identities than lead; chimp/siamang orthology is moderate.'),
'C041': ('TTLL2, UNC93A, HPAT5 in spacer',
 'Homologous IR in all seven assemblies: human/Pan ~25-27 kb, gorilla ~9 kb, orangutans ~23 kb, siamang ~14 kb.',
 'Substantial arm expansion/contraction and spacer remodeling; species-specific ancestral transitions are not resolved.',
 '20 carriers including nine strict and 122 tumors with generic paired BND support. Long spacers and partial gorilla/siamang homologous coverage complicate full-arm equivalence.'),
'C193': ('FBXW10, FOXO3B, TBC1D28, TVP23B spacer',
 'Human/bonobo IR versus directly repeated human-arm-like blocks in chimp, validated by block-pair alignment. Four remaining orthologous windows unresolved.',
 'Orientation difference within human/Pan; no reliable polarization or event count across the full tree.',
 'Interesting direct-versus-inverted alternative, but six broad-only ALNTRUNC carriers, median d=0.089, no d<=0.05 records, and four unresolved species. Exploratory tenth choice.'),
'C044': ('RHCE/RHD, RSRP1; TMEM50A spacer',
 'Human ~19.7 kb IR versus Pan ~12.1 kb homologous IR; other species have one aligned block or unresolved counterpart geometry.',
 'Possible human arm expansion/reorganization; deeper ancestral architecture unresolved.',
 'Nine carriers including eight strict and generic tumor BND support; paralogy complicates deeper comparison. Nominated from evidence, not prior locus fame.'),
'C005': ('GPAT2; ANKRD36C spacer',
 'Human ~49 kb IR versus Pan ~40 kb homologous IR; other local catalogue IRs lack equivalent human-arm support.',
 'Human/Pan size remodeling in a complex duplicated region; no secure outgroup absence claim.',
 '223 broad/117 strict carriers, but complex duplication and nearby C022 region mean these are not independent regional examples.'),
'C001': ('Intergenic LINE/L1 arms',
 'Human ~15.9 kb IR; Pan ~1.5 kb and orangutan ~2.4 kb local IRs align to only small fractions of human arms. Gorilla/siamang counterpart architecture unresolved.',
 'Possible human expansion/reorganization; small partial matches do not establish ancestral full-arm structure.',
 '178 broad/177 strict carriers, but full-length orthologous duplicated modules are insufficiently established.'),
'C006': ('H2AC18/19, H3C14/15, H4C14/15 histone genes',
 'Conserved ~26-27 kb IR and ~6.4-6.8 kb spacer in all seven assemblies.',
 'Strong architectural conservation; no evidence here for conserved inversion instability in nonhuman species.',
 '174 broad/115 strict carriers, clear seven-species orthology. Excellent conserved control but weaker evolutionary-change case study.'),
}

def fmt_call(r):
    return f"IR {int(r['arm_len_left'])/1000:.2f}/{int(r['arm_len_right'])/1000:.2f}; S={int(r['spacer_len'])/1000:.3f}; {float(r['identity_pct']):.2f}%"
def arch(cid,s):
    w=W[s][cid];r=BEST[s].get(cid)
    if w['orthology_status']=='unresolved': return 'U: orthology unresolved'
    q='M' if w['orthology_status'].startswith('moderate') else 'S'
    if cid=='C022':
        txt={
          'chimpanzee': fmt_call(r)+'; validated IR blocks 81.5/81.9 kb, gap 76.7 kb',
          'bonobo':fmt_call(r)+'; validated inverted blocks',
          'gorilla':'DR blocks 82.5/74.2 kb; gap 1558.8 kb; 95.94%; local 43.2 kb IR lacks human-arm support',
          'sumatran_orangutan':'3 homologous blocks 50.7/50.7/51.4 kb, mixed DR+IR, pair identity 99.17-99.55%; local IR 212 kb has partial homology',
          'bornean_orangutan':'IR blocks 50.7/51.7 kb; gap 562.4 kb; 97.93%; local IR 115.5 kb has partial homology',
          'siamang':'Paired homologous architecture unresolved; local 2.6 kb IR lacks arm support'}[s]
    elif cid=='C187': txt='One full ~10.7 kb homologous block; no supported equivalent IR'
    elif cid=='C173' and s=='bonobo':txt='One full ~6.1 kb homologous block; local 1.8 kb IR is not equivalent'
    elif r and r['arm_supported']=='True':
        txt=fmt_call(r)
        if min(float(r['human_arm_fraction_L']),float(r['human_arm_fraction_R']))<.6:txt+='; partial human-arm homology'
    elif cid=='C193' and s=='chimpanzee':txt='DR blocks 18.7/21.7 kb; gap 274.4 kb; 98.69%, sequence validated'
    else:
        txt='No supported equivalent IR'
        if r:txt+=f"; local {int(r['arm_len_left'])/1000:.1f}/{int(r['arm_len_right'])/1000:.1f} kb IR lacks two-arm homology"
        if w['homologous_block_architecture']=='one_aligned_block_no_absence_claim':txt+='; one aligned human-arm-like block'
        else:txt+='; arm-copy architecture unresolved'
    return q+': '+txt

rankrows=[]
for pool,order in [('broad_PASS',BROAD),('both_confident',STRICT)]:
 for rank,cid in enumerate(order,1):
    r=H[cid];genes,obs,inf,why=CURATED[cid]
    rankrows.append(dict(pool=pool,rank=rank,candidate_id=cid,ir_id=r['ir_id'],n_carriers_broad=r['n_samples'],n_carriers_both_confident=r['n_confident_samples'],observed_architecture=obs,evolutionary_hypothesis=inf,genes_context=genes,case_study_assessment=why))
write('rankings_both.tsv',rankrows)

top=[]
for rank,cid in enumerate(BROAD,1):
 r=H[cid];t=TCGA[r['ir_id']];genes,obs,inf,why=CURATED[cid]
 top.append(dict(rank=rank,candidate_id=cid,**r,tcga_transfer_usable=t['both_arms_lifted_ge95pct'],tcga_tumors_generic_paired_BND=t['n_tcga_tumors'],tcga_paired_BND_callset_events=t['n_existing_paired_BND_callset_events'],**{s:arch(cid,s) for s in SP},observed_architecture=obs,evolutionary_hypothesis=inf,notable_genes_context=genes,case_study_assessment=why))
write('top_candidates.tsv',top)

# A full 198 x 6 table, retaining orthology/coverage rather than silently calling
# unaligned or out-of-catalogue loci absent. All candidate calls remain separate.
cross=[]
for cid in H:
 for s in SP:
    w=W[s][cid];r=BEST[s].get(cid,{})
    ps=[p for p in PAIRS[s] if p['candidate_id']==cid]
    q=QUALITY[s].get(cid,{})
    cross.append(dict(**w,human_ir_id=H[cid]['ir_id'],best_local_IR_json=json.dumps(r,sort_keys=True),whole_window_self_validation=q.get('validation_status','not_targeted'),window_n_fraction=q.get('n_fraction',''),homologous_block_pair_validations_json=json.dumps(ps,sort_keys=True),curated_summary=arch(cid,s) if cid in CURATED else ''))
write('cross_species_architecture.tsv',cross)

def mdtable(headers,rows):
    return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(str(v).replace('|','/') for v in row)+' |' for row in rows])
humanrows=[]
for row in top:
 cid=row['candidate_id'];r=H[cid];t=TCGA[r['ir_id']]
 bnd=t['n_tcga_tumors']+' tumors' if t['both_arms_lifted_ge95pct']=='True' else 'transfer unresolved'
 humanrows.append([f"{row['rank']}. {cid}",r['ir_id'],f"{r['chrom']}:{int(r['left_start_0based'])+1:,}–{int(r['right_end_0based']):,}",f"{int(r['arm_len_left'])/1000:.2f}/{int(r['arm_len_right'])/1000:.2f}; {int(r['spacer_len'])/1000:.3f}",f"{float(r['identity_pct']):.2f}",f"{r['n_samples']}/{r['n_confident_samples']}; {r['n_distinct_exact_cut_pairs']} cuts",f"FLAG {r['n_FLAG_only_events']}; ALNTRUNC {r['n_ALNTRUNC_only_events']}; BND: {bnd}",CURATED[cid][0]])
matrix=[[cid]+[arch(cid,s) for s in SP] for cid in BROAD]
assess=[[cid,CURATED[cid][2],CURATED[cid][3]] for cid in BROAD]
strictrows=[[i,cid,H[cid]['n_confident_samples'],H[cid]['n_samples'],CURATED[cid][0],CURATED[cid][3]] for i,cid in enumerate(STRICT,1)]
context=[]
for cid in BROAD:
 r=H[cid]
 context.append([cid,f"{float(r['repeat_fraction_L']):.0%}/{float(r['repeat_fraction_R']):.0%}",f"{float(r['segdup_fraction_L']):.0%}/{float(r['segdup_fraction_R']):.0%}",f"{float(r['inverted_segdup_fraction_L']):.0%}/{float(r['inverted_segdup_fraction_R']):.0%}",r['best_shared_te_family'] or '—',f"{float(r['median_d']):.5f}",f"{float(r['fraction_d_le_0_05']):.1%}"])

report=f'''# Primate IR case-study candidates from both HPRC evidence pools

**Recommend C022 as the lead orientation/copy-architecture story, C034 as the clean complete seven-species comparison, and C187 as the provisional human-gain alternative.** C173 is the next broader-only option, with more human carriers than C187 but a less complete outgroup arm-copy reconstruction.

The two evidence pools agree on C022 and C034. Broadening discovery adds credible architectural hypotheses; it does not make the added ALNTRUNC calls sequence-resolved or establish independent recurrent inversion origins. No IRF was rerun. Candidates were nominated from human inversion support and existing large-IR calls, then compared across orthologous windows; gene names were added after nomination.

## Evidence pools and discovery scope

- **Broad PASS:** 14,928 eligible individual-level PAV inversion records; 7,951 map to opposite arms of the same IR, supporting 772 catalogue IR calls.
- **Strict:** 4,738 records with both reported endpoints in that individual's dipcall confident regions; 2,571 paired records, supporting 161 IR calls.
- **Cross-species screening:** all original 161 supported calls retained, plus 37 new calls selected from 80 larger, cleaner overlap-group representatives. Total 198 human calls × six nonhuman assemblies. The full 772-call human evidence table remains available in the broader analysis; evolutionary architecture was not exhaustively reconstructed for all 772.
- Additional-review priorities: both arms ≥5 kb, ≥5 supporting individuals, arm identity ≥90%, median homologous-offset d≤0.10, and not both arms ≥50% non-ct CenSat. These are practical case-selection priorities, not exclusions from the broader HPRC analysis. The 80 candidates come from the existing 141 ≥80% reciprocal-both-arm overlap-group representatives. Original 161 calls remain eligible regardless of these new-review priorities.
- Rankings are curated for a paper case study, weighing orthology and interpretable structural change alongside human evidence. They are not statistical posterior probabilities. Nearby/nested calls and overlapping duplication complexes are not independent loci.

## Top ten using broader discovery

Human coordinates below are **hs1, 1-based inclusive spans encompassing both arms**. Exact separate arm coordinates are in `top_candidates.tsv` and are **0-based half-open**. Arms and spacer are in kb. Carrier counts are broad / strict, counting distinct individuals with a mapped record, not allele frequencies. Cut counts are distinct exact coordinate representations, not independent alleles or recurrent mutational origins. BND support is from existing tumor calls and is generic SV evidence, not inversion or CNV classification.

{mdtable(['Rank / ID','Human IR ID','Human span','L/R arms; spacer (kb)','Arm identity %','Carriers broad/strict; exact cuts','Human call/SV evidence','Genes/context'],humanrows)}

The requested six-species comparison is separated below to keep the human evidence readable. `S`/`M` mean strong/moderate **flank-based orthology inference**, not certainty of full repeat-copy equivalence; `U` means unresolved orthology. Standard entries are catalogue IR L/R arm lengths; S=spacer, all in kb, followed by arm identity. Nonhuman catalogue calls are inverted (+/−); explicitly labeled DR/IR blocks are sequence-alignment-defined homologous blocks, whose boundaries and identity metrics differ from IRF arms. A lack of supported equivalent IR is not a biological absence claim.

{mdtable(['ID']+NAMES,matrix)}

{mdtable(['ID','Conservative evolutionary interpretation','Why strong / weak'],assess)}

## Strict-pool ranking

The strict pool produces a different supporting cast, while retaining the same two leaders. Only strict-supported calls are eligible here; human carrier counts below also show broad support for context. Deeper architecture for the four strict-only table additions is in `cross_species_architecture.tsv`.

{mdtable(['Rank','ID','Strict carriers','Broad carriers','Genes/context','Case-study assessment'],strictrows)}

C005 is in the nearby chr2 duplicated region containing C022-related sequence and should not be presented as an independent regional replication. C006 is a valuable conserved-architecture control; this analysis has no nonhuman inversion cohort and cannot demonstrate conserved inversion instability across species.

## Recommended story and figures

**1. C022: copy orientation changes in a high-identity large duplicated region associated with human inversions.** Human has 82.7/82.6 kb inverted arms at 99.16% catalogue identity, separated by 82.9 kb, and 49 HPRC carriers including 45 strict. Human and Pan show inverted homologous copies. Gorilla contains two validated directly repeated homologous blocks (~82.5/74.2 kb, 95.94% aligned identity, ~1.56 Mb apart), with moderate flank orthology. Sumatran orangutan has three validated homologous blocks in mixed direct/inverted orientations; Bornean orangutan has an inverted pair. Siamang paired architecture remains unresolved. These observations justify an orientation/copy-architecture story, but not a count of independent orientation flips or a unique ancestral state.

Proposed panels: **primate cladogram → human IR and sequence-validated homologous blocks → HPRC reported cut correspondence**, with strict and additional records distinguished. Label large gaps, block-versus-IRF boundaries, and uncertain gorilla orthology. Reported cuts are not assembled junction sequences. The prepared figure uses this structure:

![C022 case-study draft]({P}/plots/lead_C022_case_study.png)

**2. C034: conserved IR, substantial arm/spacer remodeling.** All seven assemblies have a supported homologous IR. Pan has longer arms and nearly closed spacers (113/134 bp), whereas human has a 4,674 bp spacer. Human FLAG-DEN support includes 38 carriers, 19 strict. This is the cleanest full-tree figure. However, reported human boundaries sit at the outer arm edges, so the figure explicitly plots boundary distances rather than implying resolved homologous recombination junctions.

![C034 alternative figure]({P}/plots/lead_C034_case_study.png)

**3. C187: candidate human-lineage gain of an inverted duplicated configuration.** Human has two 10.7 kb inverted arms at 99.12% identity. Both human arms align over essentially their full lengths to the same single block in each nonhuman assembly; no supported equivalent two-arm IR was found. Five ape flank inferences are strong and siamang is moderate. Eight human carriers, all broader-only ALNTRUNC, plus generic BND in two tumors are insufficient for a strong mechanistic claim without inversion-call validation. Use “candidate human-lineage architectural gain/rearrangement,” not “proven human-specific inversion hotspot.”

C173 can replace C187 if stronger carrier support is more valuable than the cleaner human-versus-all-outgroups contrast: 28 broad-only carriers, strong flanks in all six species, human/chimp/gorilla IRs versus one full bonobo homologous block. Bonobo arm loss/divergence is a hypothesis, and incomplete outgroup homology prevents a firm ancestral-absence claim.

## Existing annotation reused

{mdtable(['ID','RepeatMasker L/R','SD L/R','Inverted-SD L/R','Shared TE family','Median d','Records d≤0.05'],context)}

SD and inverted-SD fractions are positional context, not independent evidence of inversion causation. Gene annotations are positional and do not establish gene disruption. Actual `ct_*` and non-`ct_*` CenSat overlaps are retained separately in machine-readable human tables; broad centromeric transition labels were not treated as satellite sequence. Existing annotations were reused rather than rebuilt.

TCGA support reuses existing hs1→hg38 chains and paired BND intersections. Both arms must transfer ≥95% in one chain each, to the same chromosome/strand and non-overlapping intervals. Unusable transfers are reported as unresolved, not zero support. Events are deduplicated by `(file_id,event_index)` and tumors by tumor-sample identifier; callset events may still represent the same biological event. No inversion-specific classification or individual-level CNV result is inferred from these BNDs.

## Orthology, validation, and inference limits

Observed: retained catalogue IR geometry, target sequences, aligned homologous-block orientation, human reported PAV cuts, and existing positional annotations. Inferred: orthologous windows from multiple outer flanks and duplicated-module correspondence. Hypothesized: gains/losses, expansions, and orientation-change history. One primary assembly per species does not establish species-fixed architecture or population frequencies.

Outer human flanks were aligned against the existing six genome indices. Candidate anchor hits require primary alignment, MAPQ≥10, ≥50% query aligned, and ≥80% aligned identity, plus consistent chromosome, strand, and order. Strong windows require both anchors MAPQ≥20, query fractions≥80%, and ≥3 corroborating flank hits; these hits are evidence of consistency, not necessarily statistically independent because some flanks overlap. Moderately supported windows retain weaker anchor coverage. Repetitive arm alignments are used within these inferred windows; arm MAPQ is not used to define orthology.

All existing retained IR calls with minimum arm ≥1 kb were considered in each inferred window, without the earlier relative-human-arm-length cutoff. Best local calls were ranked by two-arm homology support and size, not coordinate matching. The automated `arm_supported` threshold accepts partial matches (≥25% normalized overlap at both target arms); it does not establish full-arm equivalence. `human_arm_fraction_L/R` are bounded estimates from target overlap × query aligned fraction, assuming locally linear mapping. The compact tables explicitly flag partial coverage where relevant; all raw calls/hits remain available.

Twenty targets underwent bounded whole-window self-alignment; C022 had an additional targeted pass. Windows >3 Mb or exceeding 30 seconds retain skipped/timeout status, not an absence label. For C022, C184, C192, and C193, spatially distinct human-arm-like blocks were also extracted and aligned pairwise. All 30 targeted pairs passed ≥80% identity and ≥60% coverage of each extracted block, with zero N bases and no orientation disagreement. These alignments validate orientation of the tested copies; they do not prove uniqueness of copies or perfect full-arm boundary correspondence. Some full-window alignments timed out, including relevant C022/C193 windows, but their reported block-pair orientations were independently validated. Quality/status tables retain this distinction.

No counterpart call, one detected arm, or an unresolved alignment cannot by itself prove repeat loss. Diverged, shortened, or distant copies and structural rearrangements may evade this workflow. Small local IRs without human-arm homology were not treated as orthologous equivalents. Full-window quality tables and exact block coordinates/hashes make these limits reviewable.

HPRC PAV records are individual-level calls; the 49/38/etc. carrier totals do not count independent inversion origins. ALNTRUNC-DEN/NODEN supports alignment-based inversion calling, not sequence-resolved breakpoint junctions. FLAG support likewise is not independently experimental confirmation. Recurrent *observations across individuals* are established; recurrent *mutation events* are not established by these records or exact cut multiplicity alone. Confidence-region membership is an ascertainment annotation, not a gold-standard validation label.

## Reproducibility and files

- `rankings_both.tsv`: two curated top-ten lists with evidence and interpretation.
- `top_candidates.tsv`: top ten with all human metrics, six species summaries, context, and limitations.
- `cross_species_architecture.tsv`: all 198 × six windows, best local call, quality status, and tested block pairs.
- `human_all_paired_ir_loci.tsv`, `candidate_selection.tsv`, `selection_audit.json`: frozen nomination inputs and review priorities. IDs C001–C161 retain the original scan order; C162–C198 are added candidates. IDs are local aliases; full human IR IDs are the stable keys.
- Six species' `orthology_windows`, `candidate_ir_calls`, `locus_arm_hits`, `sequence_quality`, and `sequence_validation` TSVs retain source coordinates and unresolved states. `homologous_pair_validation.tsv` files include exact block coordinates, orientation, identities, aligned coverage, N fractions, and SHA256 hashes.
- `homologous_block_sequence_evidence.tar.gz` contains the extracted tested block FASTAs, pairwise PAFs and alignment logs for independent review; a durable unpacked copy is also retained remotely.
- `tcga_paired_bnd_support.tsv`: existing annotation intersections and transfer audit, including unresolved transfers.
- `prepare_additional_queries.py`, `compare_species.py`, `validate_locus_architecture.py`, `validate_homologous_pairs.py`, `reuse_tcga_sv.py`, and Slurm scripts document remote computation; `build_report.py` and plotting scripts rebuild presentation artifacts.
- TACC jobs 1064088 (scan), 1064095 (final comparison/self-validation), 1064096 (extra validation), and 1064097 (block-pair validation) completed with exit 0. Minimap2 2.31-r1302 was used; no IRF or annotation reconstruction was run.
- Remote durable analysis: `$DWIRF_REPO_ROOT/experiments/primate_sv_case_study_both_20261010`. Large original PAF files and intermediate sequences are retained there or in the documented scratch workspace; hashes and exact coordinates are local. Query audit: 1,211 new queries / 110,875,756 bp, zero Ns, 2,947 total reused/new metadata entries.
- Broader HPRC analysis and its input provenance: [REPORT.md]({P.parent}/hprc_r2_pav_inversion_ir_broad_20261010/REPORT.md). Original scan/annotation context: `../primate_sv_case_study_20261010`; existing sweeps: `../t2t_primate_dwirf_comparison_20260913/comparative_summary/catalogue_manifest.tsv`.

`analysis_checks.json` records consistency checks; `SHA256SUMS.txt` fingerprints the delivered files. The report and plots are review drafts, not definitive ancestral-state or inversion-mechanism conclusions.
'''
(P/'REPORT.md').write_text(report)

assert len(H)==198 and all(len(W[s])==198 for s in SP)
assert len(cross)==1188 and len(top)==10 and len(rankrows)==20
assert all(int(H[c]['n_confident_samples'])>0 for c in STRICT)
assert all(int(H[c]['n_samples'])>=int(H[c]['n_confident_samples']) for c in H)
for s in SP:
 for r in CALLS[s]:
    assert all(0<=float(r[k])<=1.00000001 for k in ['human_arm_fraction_L','human_arm_fraction_R'])
    assert int(r['left_end_0based'])-int(r['left_start_0based'])==int(r['arm_len_left'])
    assert int(r['right_start_0based'])-int(r['left_end_0based'])==int(r['spacer_len'])
assert all(r['validation_status']=='validated' and r['human_arm_orientation_inference']==r['validated_orientation'] for s in SP for r in PAIRS[s])
assert sum(len(PAIRS[s]) for s in SP)==30
for s in SP:
 for r in PAIRS[s]:
    assert float(r['identity_pct'])>=80
    assert min(float(r['query_aligned_fraction']),float(r['target_aligned_fraction']))>=.6
    assert float(r['block1_n_fraction'])==float(r['block2_n_fraction'])==0
 for r in QUALITY[s].values():
    if r['n_fraction']:assert float(r['n_fraction'])==0
 for cid in ['C187']+(['C173'] if s=='bonobo' else []):
    hits=read(P/f'{s}.locus_arm_hits.tsv')
    lr=[max((r for r in hits if r['query']==cid+'_'+side),key=lambda r:float(r['qfrac'])) for side in ['L','R']]
    assert all(float(r['qfrac'])>=.99 and float(r['identity'])>=.95 for r in lr)
    a,b=lr
    overlap=max(0,min(int(a['te']),int(b['te']))-max(int(a['ts']),int(b['ts'])))
    assert overlap/max(int(a['te'])-int(a['ts']),int(b['te'])-int(b['ts']))>=.99
queries=read(P/'human_extended_queries.tsv')
assert len(queries)==2947 and all(float(r['n_fraction'])==0 for r in queries)
old=read(P.parent/'primate_sv_case_study_20261010/human_all_paired_ir_loci.tsv')
assert [r['ir_id'] for r in old]==[H[f'C{i:03d}']['ir_id'] for i in range(1,162)]
sel=read(P/'candidate_selection.tsv')
assert sum(r['new_to_cross_species_scan']=='1' for r in sel)==37
assert sum(r['large_clean_review']=='1' for r in sel)==80
audit=dict(human_candidates=len(H),species=6,cross_species_rows=len(cross),broad_top10=BROAD,strict_top10=STRICT,
 pair_validations=30,pair_orientation_disagreements=0,
 quality_status_counts={s:dict(Counter(r['validation_status'] for r in QUALITY[s].values())) for s in SP},
 checks='PASS: dimensions, preserved original IDs, selection counts, strict support, carrier nesting, bounded coverage, catalogue coordinates, all 30 pair validations/orientations/coverage/Ns, C187 and bonobo C173 full-block correspondence, query and target N checks',
 note='Ranks are curated judgments; no claim of independent loci, recurrent origins, fixed species states, or absence from missing catalogue calls.')
(P/'analysis_checks.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2))
