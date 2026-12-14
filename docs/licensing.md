# Software licensing and attribution

## IRF-derived detector

DW-IRF adapts Inverted Repeats Finder (IRF) 3.09 by Gary Benson and Yevgeniy Gelfand. Copyright © 1999–2025 Gary Benson for upstream IRF. Upstream IRF is licensed under the GNU Affero General Public License, version 3 or later (AGPL-3.0-or-later). This is the compatible license for the IRF-derived detector. The repository's [LICENSE](../LICENSE) is the unmodified upstream license text. Keep the inherited notices and the dated DW-IRF modification notices. [Upstream IRF at the pinned revision](https://github.com/Benson-Genomics-Lab/IRF/tree/0984322736060f9a06fabc8c53ffa0a2775c8dc8)

The DW-IRF source snapshot dated 26 November 2026 modifies `irf.3.c`, `irfrun.h`, `align.h`, `centerlist.11.03.h`, `easylife.c`, and the detector Makefile. Changes include distance-windowed seed history, cache and suppression logic, coordinate and metrics reporting, and build and portability changes. Use upstream IRF 3.09 for the BL-IRF benchmark.

The repository distributes source. If distributing detector binaries, provide corresponding source and build scripts under the applicable terms. The current Makefile links Easy Life into the executable, so preserve the ability to modify the library and relink the executable when using the LGPL combined-work permission.

## Easy Life and Loudon excerpts

Yevgeniy Gelfand's Easy Life code carries a GNU Lesser General Public License version 2.1 or later notice. Keep that notice and the accompanying [LGPL v2.1 text](../licenses/LGPL-2.1.txt). For the library code covered by the LGPL grant, the combined-work permission in LGPL v2.1 §6 can be used with the AGPL detector subject to its notice, source and relinking conditions. The LGPL grant does not itself establish rights in separately attributed excerpts.

The marked insertion-sort and quicksort adaptations in [`easylife.c`](../algorithms/DW-IRF/full_source/easylife.c) derive from Kyle Loudon, *Mastering Algorithms with C*, O'Reilly & Associates, ISBN 9781565924536. The publisher provides the corresponding examples as `issort.c` and `qksort.c`. Its book-specific policy permits incorporating several code excerpts in programs, subject to its stated limits and any file-specific terms. The existing attribution is preserved. The policy does not expressly grant AGPL or LGPL relicensing of the excerpts or establish the full terms for downstream redistribution of the combined detector. Preserve this distinction when describing the detector license. [Publisher's example code and terms](https://resources.oreilly.com/examples/9781565924536/-/blob/master/README.md)

## Original contributions

Archit Patil releases his original DW-IRF contributions under the GNU Affero General Public License, version 3 or later (AGPL-3.0-or-later). This grant covers his contributions to the detector, standalone runners, tests, analysis and plotting scripts, and software documentation to the extent he holds the rights to license them. See the [license text](../LICENSE).

The grant applies to Archit Patil's contributions. Other contributors' and institutions' interests require their own grants where applicable. Inherited components and separately licensed materials retain their stated terms.

## Data and artwork

Software licenses apply to code. Data and artwork retain their own terms.

| Material | Source and reuse terms |
| --- | --- |
| Published DW-IRF genome-wide catalogues | The public record lists CC BY 4.0 for the deposited catalogue files. Cite the deposit. [Zenodo record](https://zenodo.org/records/24568340) |
| Demo inputs | The FASTAs in [`examples/`](../examples/README.md) are synthetic and contain no external sequence. Include them in the authors' release confirmation for original materials. |
| Reference assemblies and annotations | The ape assembly project releases its data under CC0. UCSC makes most data available for reuse and identifies source-specific exceptions. Follow the conditions for the particular assembly and annotation track used. [T2T-Primates](https://github.com/marbl/Primates#data-reuse-and-license) · [UCSC data terms](https://genome.ucsc.edu/conditions.html) |
| HPRC and other public study inputs | HPRC identifies consortium-produced data as public domain and supplies data-use best practices. Cite the source studies for retained summaries and preserve any terms specific to other input datasets. The external Fernández-Luna catalogue is linked for retrieval and analyzed through retained summaries. [HPRC data use](https://humanpangenome.org/data-use/) · [External catalogue](https://github.com/MendelianGenomicsLIIGH/Genome-wide-maps-intrachromosomal-repeats-in-three-human-genome-assemblies) |
| TCGA-derived outputs | The figure workflow uses processed summaries. Participant-level inputs are external. Verify that the applicable study agreement permits public redistribution of the retained derivatives from controlled-access inputs. The GDC's open-data policy does not settle the terms of those inputs. [GDC analysis policy](https://gdc.cancer.gov/analyze-data/data-analysis-policies) |
| Figure artwork and rendered figures | The [figure index](../reproduction/figures/README.md) identifies the bundled artwork, plots and masters. Confirm the grant from the artwork rights holders for the algorithm artwork, crops and their reuse in rendered figures. |

## Author confirmations still needed

- Confirm any additional grants needed for contributions or synthetic examples whose rights are held by others.
- Confirm the scope of permitted downstream redistribution of the two inherited Loudon adaptations under the detector's combined-work terms.
- Confirm that the applicable controlled-access agreements permit redistribution of the bundled TCGA-derived summaries and obtain the artwork rights holders' release grant.
