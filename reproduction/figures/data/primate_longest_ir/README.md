# Longest-IR distribution across seven primates

Each row is one species’ longest **retained** IR, ranked by mean arm length.
Each is compared against all seven primary assemblies: 49 source–target
comparisons and 98 arm comparisons. These are scan maxima: the original DW-IRF
MaxLength setting was 2,000,000 bp, and gapped genomic arms can slightly exceed
that length. No IRF or annotation reconstruction was run.

The human source is chr1:121,843,947–123,573,134 and
124,130,517–125,858,693 (1-based inclusive), with 1.729/1.728 Mb arms,
a 557,382 bp spacer, and 92.3247% catalogue arm identity. Both arms fall wholly
inside the existing `hor_1_5(S1C1/5/19H1L)` alpha-satellite annotation.

## Figures

- `plots/seven_by_seven_distribution.{pdf,png}`: source left/right arm sequence
  coverage anywhere in each target genome. Cells name the chromosome with the
  greatest source coverage and the number of additional sampled chromosomes.
- `plots/orthologous_neighbourhoods.{pdf,png}`: chromosomes inferred from flanks,
  separately from the sequence-family distribution. Broad two-flank regions,
  terminal inferences, single-anchor hints, and unresolved states have distinct
  colours. A chromosome neighbourhood is not an equivalent IR call.
- `plots/{species}_longest_ir_distribution.{pdf,png}`: genome-wide mapped
  positions for each source’s two arms across all seven targets. Assembly
  chromosome numbers appear along every row; native arm coordinates and broad
  flanking brackets are marked separately.
- `plots/native_longest_ir_architectures.{pdf,png}`: the seven original IR
  geometries, with actual arm/spacer lengths, identities, and chromosome names.

## Direct observations and interpretation

The human left/right arms have qualifying mapped sequence covering 68.9/66.7%
in chimpanzee, 76.7/73.1% in bonobo, and 72.5/62.9% in gorilla. Matches occur on
multiple chromosomes, often outside the HSA1 chromosome. This is satellite-family
homology; it does not establish a conserved 1.73 Mb IR on each of those chromosomes.
The present mapping has no qualifying human-arm matches in either orangutan or
siamang; that is **unresolved similarity, not demonstrated absence**.

The orangutan source repeats share extensive sequence across the two orangutan
assemblies even though the two longest source calls are at different loci:
Sumatran chr18/HSA16 and Bornean chr3/HSA4. Shared sequence alone therefore
cannot identify the orthologous longest-IR locus.

Chimpanzee and bonobo have directly observed approximately 2 Mb IR arms at
opposite ends of their HSA19 chromosomes. Independent inward gene/flank anchors
place the respective ends in corresponding genomic neighbourhoods. For the
siamang source, terminal anchors place its two neighbourhoods on distinct
chromosomes in several other species (including human chr14/chr2 as a weaker
terminal-anchor hint), consistent with the existing chromosome-synteny summary.
These are orthology/rearrangement inferences, not resolved ancestral IR states.

The gorilla Y source remains unresolved outside gorilla. The evidence does not
support calling it gorilla-specific from this analysis.

## Methods and limits

The analysis reused seven complete catalogues (200.71 million retained calls in
total), the six existing minimap2 indexes, existing primary FASTAs, and the human
CenSat BED. A human index was constructed from the existing chromosome FASTAs.
Minimap2 v2.31-r1302 `asm20 -c --cs=short -N10 -p0.5 -t8` mapped nonoverlapping
50 kb arm tiles (short final tiles retained). Reported blocks require at least
50% of the query tile, at least min(10 kb, half the query length), and >=70%
alignment identity. The union of covered query positions is the source-arm
coverage; secondary mappings never count the same source base twice. Target
chromosome counts and target bp coverage are sampled lower bounds.

Separate 100 kb flanks were sampled on both sides of each arm at distances
0, 100 kb, 500 kb, 1 Mb, 2 Mb, 5 Mb, 10 Mb, 20 Mb, and 30 Mb. Two-sided brackets
require primary alignments with MAPQ>=20, >=70% identity/coverage, shared
chromosome/strand, and consistent order. Distant brackets can span tens of
megabases and overlap one another: they establish a broad neighbourhood, not
two resolved repeat arms. At near-terminal source arms, two nonoverlapping
collinear inward flanks within 10 Mb support a one-sided terminal-region
inference; one flank is recorded only as a hint. Target terminal regions must
lie within the outer 25% of the target chromosome.

**The tiled mapper is not calibrated to recover full paired architecture.**
It recovers the native source sequence at 100% coverage, but does not recover
both known IR copies for several native controls under its secondary-score
filter and repeat seeding. Consequently, the main figures report sequence
distribution and anchor evidence. No absent/gained IR, ancestral state, or full
cross-species copy equivalence is inferred from missing alignments.

`data/matching_ir_calls.tsv` and the counterpart columns in
`data/comparison_summary.tsv` are exploratory catalogue nominations. Existing
calls with arms >=10 kb were streamed per target; up to 200 nominees per
selection were reranked using exact CIGAR projections and source positions shared
by both target arms. They are not an exhaustive orthologous-IR inventory.

## Data, provenance, and reproduction

- `data/largest_ir_by_genome.tsv`: unchanged original calls, **1-based inclusive**.
- All other interval tables: **0-based half-open**.
- `data/arm_distribution.tsv`, `mapped_arm_blocks.tsv`: numerical sequence evidence.
- `data/locus_regions.tsv`, `orthologous_arm_brackets.tsv`,
  `terminal_anchor_regions.tsv`, `flank_anchors.tsv`: inference and its evidence.
- `data/query_metadata.tsv`, `sequence_audit.json`: exact queries, N content, and
  sequence hashes; extraction uses real FASTA header offsets rather than the
  source FAI files’ incorrect offsets.
- `data/validation.json`: native controls, mapper limitations, and consistency checks.
- `data/catalogue_manifest.tsv`, `human_catalogue_manifest.tsv`, `mapping.sha256`,
  `SHA256SUMS.json`: source paths and checksums. Raw PAFs remain on Vista. Human chr9 uses the canonical repository copy
  (318,873 calls), replacing an alternate remote version with 308,731 calls; see
  `data/human_chr9_catalogue_audit.json`.
- Reproducible analysis scripts: `experiments/longest_ir_distribution_20261017/`.
  TACC jobs 1077641/1077649 completed initial mapping/scanning; 1077944 added
  distant flanks and exported the independently requested CNA null draws.

Run the existing local analysis environment:

```bash
python experiments/longest_ir_distribution_20261017/finalize.py
python experiments/longest_ir_distribution_20261017/infer_terminal_regions.py
python reproduction/figures/data/plotter.py primate_longest_ir
```

The old `primate_comparison/plots/primate_longest_ir_similarity` compares only the
seven longest calls to one another. It is not the seven whole-genome comparison
provided here.
