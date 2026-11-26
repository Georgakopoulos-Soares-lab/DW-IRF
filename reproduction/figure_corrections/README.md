# Main figure build

This directory rebuilds Figures 1–5. The notebooks and processed inputs are in [paper_data](../paper_data/README.md). Figure S1–S5 use the [supplementary build](../supplementary_figures/README.md).

From the repository root, with the optional [figure dependencies](../../docs/reproduction.md#figures-from-processed-data) installed:

```sh
python reproduction/build_figures.py --set main --artwork-dir "$DWIRF_ARTWORK_DIR" --output results/figures
```

The artwork directory supplies original manuscript assets `image4.png`, `image7.png`, `image8.png` and `image9.png`. The script crops the algorithm and breakpoint drawings and the main Figure 5 artwork. It also exports the rerun notebook cells and a source manifest. Output includes a PDF preview and standalone figures in PDF, SVG and 600 dpi PNG.

Use [ARTWORK_SHA256SUMS.txt](ARTWORK_SHA256SUMS.txt) to identify the exact four artwork inputs.
