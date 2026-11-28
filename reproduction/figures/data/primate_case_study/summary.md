# Top five primate IR case studies

Paper-facing subset of the completed broad/strict HPRC case-study analysis. Original experiment data are preserved. No IRF or annotation rebuild was run.

| ID | Human IR ID | Human span (hs1, 1-based inclusive) | L/R arms; spacer (kb) | Identity | Carriers broad/strict | Context |
| --- | --- | --- | --- | --- | --- | --- |
| C022 | chr2:33:D84000_LINE61 | chr2:95,920,778–96,169,046 | 82.69/82.64; 82.940 | 99.16% | 49/45 | TRIM43/TRIM43B, GPAT2, FAHD2A |
| C034 | chr14:39688:D6000_LINE445 | chr14:28,739,422–28,758,471 | 7.19/7.18; 4.674 | 99.89% | 38/19 | SNX6; overlapping LOC transcripts |
| C187 | chr7:3495:D62000_LINE458 | chr7:145,467,426–145,544,272 | 10.67/10.71; 55.464 | 99.12% | 8/0 | ARHGEF35, ARHGEF5; OR2A1 in spacer |
| C173 | chr13:141310:D22000_LINE555 | chr13:79,045,161–79,073,916 | 6.14/6.13; 16.480 | 98.58% | 28/0 | Intergenic; RepeatMasker covers both arms |
| C004 | chr5:28139:D6000_LINE112 | chr5:65,284,937–65,303,138 | 5.95/5.95; 6.299 | 96.92% | 122/121 | Intergenic LINE/L1 arms |

## C022

Observed IR in human/Pan; validated direct homologous copies in gorilla; mixed direct/inverted copies in Sumatran orangutan and inverted copies in Bornean orangutan.

Copy orientation and spacing changed during ape evolution. Exact ancestral state, number of changes, and mechanism remain unresolved.

Best combined size, high identity, human support in both pools, and sequence-validated orientation contrast. Gorilla orthology is moderate; the locus is multicopy and siamang paired architecture is unresolved.

| Species | Architecture / orthology summary |
| --- | --- |
| Chimpanzee | S: IR 71.01/71.05; S=98.148; 99.26%; validated IR blocks 81.5/81.9 kb, gap 76.7 kb |
| Bonobo | S: IR 82.04/81.55; S=76.543; 96.66%; validated inverted blocks |
| Gorilla | M: DR blocks 82.5/74.2 kb; gap 1558.8 kb; 95.94%; local 43.2 kb IR lacks human-arm support |
| Sumatran orangutan | S: 3 homologous blocks 50.7/50.7/51.4 kb, mixed DR+IR, pair identity 99.17-99.55%; local IR 212 kb has partial homology |
| Bornean orangutan | S: IR blocks 50.7/51.7 kb; gap 562.4 kb; 97.93%; local IR 115.5 kb has partial homology |
| Siamang | M: Paired homologous architecture unresolved; local 2.6 kb IR lacks arm support |

## C034

Homologous IR in all seven assemblies; Pan arms ~11.1-11.2 kb with 113/134 bp spacers, versus human ~7.2 kb arms and 4,674 bp spacer.

Conserved IR with lineage-dependent arm and spacer remodeling; Pan spacer contraction is a hypothesis requiring ancestral reconstruction.

Cleanest complete seven-species architecture and FLAG-DEN human support. Reported human cuts lie only 2-8/7-9 bp inside outer arm edges, so junction mechanism is unresolved. Outgroup flank orthology is moderate.

| Species | Architecture / orthology summary |
| --- | --- |
| Chimpanzee | S: IR 11.11/11.12; S=0.113; 99.84% |
| Bonobo | S: IR 11.24/11.24; S=0.134; 99.95% |
| Gorilla | S: IR 8.83/8.82; S=2.474; 99.90% |
| Sumatran orangutan | M: IR 7.75/7.75; S=0.509; 99.99% |
| Bornean orangutan | M: IR 7.72/7.72; S=0.513; 99.88% |
| Siamang | M: IR 8.19/8.19; S=4.036; 99.78% |

## C187

Human has a 10.7 kb IR; each of six nonhuman assemblies has one essentially full-length human-arm-like block, with no supported equivalent two-arm IR.

Candidate human-lineage gain of inverted duplicated architecture or rearrangement; not proof of a species-fixed gain or complete absence of more diverged copies.

Strongest human-versus-six-outgroups architectural contrast. Only eight human carriers, none both-confident; all ALNTRUNC. Siamang orthology is moderate.

| Species | Architecture / orthology summary |
| --- | --- |
| Chimpanzee | S: One full ~10.7 kb homologous block; no supported equivalent IR |
| Bonobo | S: One full ~10.7 kb homologous block; no supported equivalent IR |
| Gorilla | S: One full ~10.7 kb homologous block; no supported equivalent IR |
| Sumatran orangutan | S: One full ~10.7 kb homologous block; no supported equivalent IR |
| Bornean orangutan | S: One full ~10.7 kb homologous block; no supported equivalent IR |
| Siamang | M: One full ~10.7 kb homologous block; no supported equivalent IR |

## C173

Human/chimp/gorilla have ~6.1 kb IRs with ~16.4 kb spacers; bonobo has one full homologous block. Outgroups lack a supported equivalent IR, with incomplete arm homology.

Candidate bonobo arm loss/divergence or lineage-specific duplication/rearrangement. An African-ape gain followed by bonobo loss is only one possible reconstruction.

All six flank orthology inferences are strong; interpretable Pan contrast and 28 human carriers. No strict human support, all ALNTRUNC; outgroup absence is not established.

| Species | Architecture / orthology summary |
| --- | --- |
| Chimpanzee | S: IR 6.14/6.15; S=16.419; 97.58% |
| Bonobo | S: One full ~6.1 kb homologous block; local 1.8 kb IR is not equivalent |
| Gorilla | S: IR 6.16/6.17; S=16.476; 96.80% |
| Sumatran orangutan | S: No supported equivalent IR; arm-copy architecture unresolved |
| Bornean orangutan | S: No supported equivalent IR; local 1.8/1.8 kb IR lacks two-arm homology; arm-copy architecture unresolved |
| Siamang | S: No supported equivalent IR; arm-copy architecture unresolved |

## C004

Human/Pan/gorilla have ~6 kb IRs and ~6.3 kb spacers; no equivalent human-arm-supported large IR in the three outgroups.

Candidate African-ape IR gain/expansion; ancestral absence is unproven. Small outgroup direct alignments are not established counterparts.

122 human carriers, 121 both-confident, and strong flanks in all six species. Repeat-rich ALNTRUNC calls and incomplete outgroup homology limit gain/polarity claims.

| Species | Architecture / orthology summary |
| --- | --- |
| Chimpanzee | S: IR 5.95/5.95; S=6.287; 96.59% |
| Bonobo | S: IR 5.93/5.92; S=6.290; 96.66% |
| Gorilla | S: IR 5.94/5.94; S=6.307; 99.23% |
| Sumatran orangutan | S: No supported equivalent IR; arm-copy architecture unresolved |
| Bornean orangutan | S: No supported equivalent IR; one aligned human-arm-like block |
| Siamang | S: No supported equivalent IR; local 2.0/2.0 kb IR lacks two-arm homology; one aligned human-arm-like block |

## Interpretation and figures

Each PNG/PDF contains panel A (a cladogram) and panel B (observed architecture). The human reported PAV-cut panel C is omitted; its supporting data remain in the bundle. C022 uses sequence-validated nonhuman homologous blocks; C034 uses catalogue IR arms. For C187/C173/C004, supported catalogue IRs and individual human-arm-like alignments are distinguished. One detected block and missing catalogue calls are not claims of complete biological absence. Single-block identity is human-to-block identity, not within-repeat identity. Moderate flank orthology is marked M; unmarked nonhuman rows have strong flank support. Gaps >100 kb are compressed and labeled. All comparison rows are aligned at their leftmost displayed block; they do not imply matching genome coordinates.

Human carrier counts are distinct individuals, not allele frequencies or recurrent mutation origins. Exact cut pairs are coordinate representations. PAV boundaries do not resolve junction sequences. The retained C034 boundary data cluster 2–8/7–9 bp inside outer arm edges. TCGA BND counts are generic paired-breakpoint support, not inversion/CNV classification. Ancestral gain/loss/orientation hypotheses remain distinct from observed architecture.

## Regenerate

```bash
python reproduction/figures/data/primate_case_study/assemble_data.py
python reproduction/figures/data/plotter.py primate_case_study
```

Plotting reads only adjacent `data/` inputs and shared `reproduction/figures/data/plot_common.py`. Reassembly requires the original completed local experiment directories. Figures are editable PDFs and 300-DPI PNGs. `data/source_manifest.tsv` fingerprints source files; `data/validation.json` reconciles packaged carrier and event counts.
