# DW-IRF

Distance-Windowed Inverted Repeats Finder (DW-IRF) detects approximate inverted repeats in FASTA sequences. It limits seed matches to a specified displacement window, then uses IRF's center tests and alignment to report the paired arms and spacer.

## Build and run

### System requirements

Build the detector with a C compiler and Make. Run it with Python 3. The core runner uses the Python standard library, so the demo needs no Python packages from pip. The clean-build audit used **macOS 27.2.1 (arm64)**, **Apple Clang 21.0.0**, **GNU Make 3.81**, and **Python 3.13.3**. This is the tested configuration. The demo ran on an arm64 Mac with its CPU and required no GPU or other special hardware. Figure reproduction has [separate dependencies](docs/reproduction.md#figures-from-processed-data).

### Installation and demo

Clone the repository and run the build and bundled demo from its root. To reproduce a particular manuscript version, check out its cited commit before building.

```sh
git clone https://github.com/Georgakopoulos-Soares-lab/DW-IRF.git
cd DW-IRF
make -C algorithms/DW-IRF/full_source
python3 algorithms/DW-IRF/run_dw_irf.py --help
python3 algorithms/DW-IRF/run_dw_irf.py \
  --fasta examples/perfect.fa --D 380 --W 25 --interval-size 100 \
  --out-dir results/example --no-build
cat results/example/dw_irf.stdout.txt
```

With the compiler, Make and Python already installed, the clean `make` build took **1.27 s** wall-clock on the audited machine. This timing covers compilation and linking.

The demo command with `--no-build` took **0.16 s** on the first run and **0.05 s** on each of two repeats on the same machine. It reports arms at 32–271 and 412–651, separated by 140 bp, with 100% identity. The [examples](examples) also include a five-mismatch repeat and a repeat with a 12 kb spacer.

## Usage

| Option | Meaning |
| --- | --- |
| `--fasta` | Path to an uncompressed FASTA. Use a distinct FASTA record name for each sequence. |
| `--D` | Target tuple displacement, approximately arm length plus spacer length. For equal-length arms at 240 bp and a 140 bp spacer, use 380. |
| `--W` | Half-width of the search window. Accepted seed displacements are in `[max(1, D-W), D+W]`, inclusive. Defaults to the evidence interval. |
| `--interval-size` | Local IRF evidence interval in bp. Default 1200. |
| `--tuple-index` | 0 uses all tuple streams, 1 uses 4-mers, 2 uses 5-mers, and 3 uses 7-mers. Default 3. |
| `--out-dir` | Directory for the run's output and metadata. Use a separate directory for each run. |
| `--no-build` | Use the existing binary. Build once before launching parallel runs. |

The default scoring is match +2, mismatch and indel −7, match probability 80%, indel probability 10%, and minimum score 50. To override scoring or IRF flags, pass the full raw argument list after `--`. The default list is `2 7 7 80 10 50 -d -h -ngs -r0`. The C executable's `--help` shows the inherited options.

For a distance range or multiple workers, use the [sweep and resource-planning instructions](algorithms/DW-IRF/README.md#distance-sweeps). The sweep runs individual windows in separate processes and supports a shared cache.

## Output

`dw_irf.stdout.txt` contains one `@record-name` header per record with calls, followed by space-delimited call rows. The first seven fields are left start, left end, left arm length, right start, right end, right arm length and spacer length. The next fields are percent identity, percent indels, alignment score, five composition metrics, center and average center. Arm coordinates are **1-based and inclusive**. For BED, subtract one from each start and retain each end. The default report contains coordinates and metrics.

`dw_irf.stderr.txt` records build-independent scanner diagnostics. `dw_irf_metadata.json` and `dw_irf_parameters.txt` record the command, effective search window, options and exit status.

## Tests and publication reproduction

```sh
python3 algorithms/DW-IRF/tests/test_dw_irf_cli.py
python3 algorithms/DW-IRF/tests/test_dw_irf_lagged_history.py
```

Rebuild the ten manuscript figures from the bundled processed data and artwork. Full computational reruns use external references, annotations and authorized cohort inputs as applicable. See the [figure index](reproduction/figures/README.md) and [reproduction guide](docs/reproduction.md). The [catalogue guide](reproduction/catalogues/README.md) describes the separately archived native TSV, BED12 and merged arm BED files.

The public catalogue DOI is [10.5281/zenodo.24568340](https://doi.org/10.5281/zenodo.24568340). The manuscript DOI is pending.

## Citation and license

Use [CITATION.cff](CITATION.cff) to cite DW-IRF and the catalogue deposit. [DW-IRF on GitHub](https://github.com/Georgakopoulos-Soares-lab/DW-IRF).

DW-IRF adapts Inverted Repeats Finder by Gary Benson and Yevgeniy Gelfand. Please also cite Warburton et al., *Genome Research* 14, 1861–1869 (2004). [Original IRF paper](https://doi.org/10.1101/gr.2542904)

Upstream IRF and Archit Patil's original DW-IRF contributions are licensed under GNU AGPL v3 or later. The inherited Easy Life code retains its GNU LGPL v2.1-or-later notice. See the licensing guide for inherited excerpts, other contributions, and the separate terms for data and artwork. [License text](LICENSE) · [Licensing and attribution](docs/licensing.md)
