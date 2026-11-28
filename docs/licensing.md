# Source licensing and attribution

## Inverted Repeats Finder

DW-IRF derives from IRF 3.09 by Gary Benson and Yevgeniy Gelfand. The original distribution identifies Gary Benson as copyright holder (1999–2025) and permits distribution under GNU AGPL v3 or later. [Upstream distribution](https://github.com/Benson-Genomics-Lab/IRF)

The local upstream checkout used for comparison was commit `0984322736060f9a06fabc8c53ffa0a2775c8dc8`. The root [LICENSE](../LICENSE) is its unmodified COPYING. The DW-IRF source differs from upstream in `irf.3.c`, `irfrun.h`, `align.h`, `centerlist.11.03.h`, `easylife.c` and the Makefile. DW-IRF adds distance-windowed seed history, cache and suppression logic, coordinate/metrics reports, and corresponding build and portability changes. The modified source was introduced into this repository in June 2026. Preserve the original notices and provide the complete corresponding source with any release binaries.

## Easy Life and embedded examples

`easylife.c` includes Yevgeniy Gelfand's Easy Life library notice under GNU LGPL v2.1 or later. Its notice is preserved and the [LGPL v2.1 text](../licenses/LGPL-2.1.txt) is included. A binary distribution needs a review of the combined work and the LGPL requirements for relinking the library.

The same source credits two adapted sorting routines to Kyle Loudon, *Mastering Algorithms with C*, O'Reilly, ISBN 9781565924536. O'Reilly's published examples policy permits using code excerpts in programs, with conditions for reproducing a significant portion. The upstream source includes attribution. Confirm the exact routines' terms and compatibility with the intended source and binary distribution before publishing. [Publisher's examples policy](https://resources.oreilly.com/examples/9781565924536/-/blob/master/README.md)

## DW-IRF and publication materials

Confirm the release grant for the authors' additions and standalone analysis and plotting scripts with the rights holders. The upstream license and third-party notices identify the existing terms for inherited software. Figure artwork, external data and processed derivatives have their own rights and access conditions. Obtain clearance for the aggregate tables and original artwork before distributing them. The software license grants no dataset or artwork rights.

## Distribution checklist

- Include this notice, both license texts and the corresponding buildable source with any DW-IRF binary distribution. Document modifications to the inherited IRF files.
- Use the [official IRF 3.09 source](https://github.com/Benson-Genomics-Lab/IRF) for the BL-IRF benchmark. This repository includes a reference and invocation instructions.
- Obtain the authors’ release grant for standalone software and analysis code. Resolve the inherited Loudon routines and Easy Life combined-work terms before release.
- Obtain clearance for the processed cohort derivatives, manuscript artwork and Zenodo data license. Follow the terms of the external reference and annotation providers. The original three manuscript images used to recreate crops are separate provenance inputs. Author-artwork clearance also covers the supplied high-resolution algorithm artwork, bundled crops and rendered figures.
