# Figure Design Guide for IR Manuscript

This guide is intended as a simple internal rulebook for figures in the IR manuscript. The goal is consistency, readability, and a restrained Nature Communications-style visual language.

## 1. Core color language

Use the same colors to mean the same things throughout the paper.

| Meaning | Color | Hex | Use |
|---|---|---:|---|
| Main result / IR / T2T | Blue | `#3B5FA8` | Primary data, IRs, T2T when emphasized |
| Strong contrast / exception | Red | `#B8333A` | Exceptional loci, negative contrasts, highlighted differences |
| Independent positive category | Green | `#12BD12` | Secondary biological class or positive category |
| Comparison | Orange | `#E17D3B` | Mirror repeats, alternative method, contrasting class |
| Null / background | Gray | `#6A717E` | Permutations, genome background, hg38 when secondary |
| Additional category | Purple | `#8B49B6` | Third biological category when needed |
| Text / axes | Near-black | `#222222` | Axes, text, reference lines |

### General rule
- Blue = main result
- Orange = primary comparison
- Gray = background, null, or secondary reference
- Red = strong exception or emphasized contrast
- Green and purple = additional biological categories only when needed
- Avoid rainbow palettes
- Do not rely on red and green alone to distinguish two groups
- Do not reuse the same color for different meanings across figures

---

## 2. Transparency

Use opacity to communicate importance.

| Element | Alpha |
|---|---:|
| Main result | `0.85–1.0` |
| Two overlapping histograms | `0.45–0.60` |
| Dense scatterplot points | `0.20–0.50` |
| Null/background distributions | `0.15–0.30` |
| Confidence/null interval shading | `0.15–0.25` |
| Main observed line | `1.0` |

**Rule:** important results should be visually stronger than controls or background.

---

## 3. Histograms and distributions

For comparisons such as T2T vs hg38:

- Use identical bins for all groups.
- Use blue for hg38 and red for T2T when the figure emphasizes the T2T contrast.
- Use `alpha ≈ 0.5` for overlaid distributions.
- Use `alpha ≈ 0.8–1.0` when one distribution is being emphasized.
- Use thin or no bar borders.
- Use log-scaled axes when values span orders of magnitude.
- Show medians with simple vertical lines only when useful.

Example:

- hg38: blue, alpha `0.45`
- T2T: red, alpha `0.8`

---

## 4. Null-distribution and enrichment plots

For circular-shift analyses:

- Null distribution: light gray
- 95% null interval: gray shading
- Observed value: opaque blue or vermillion
- No-enrichment reference: dashed dark line at `log2 enrichment = 0`

For summary enrichment panels:

- Point = observed log2 enrichment
- Horizontal interval = 95% circular-shift null interval

Avoid plotting all 1,000 permutations individually unless the distribution itself is the point of the panel.

---

## 5. Bar plots

Use bar plots only for a small number of discrete comparisons.

Recommended convention:

- IR = blue
- Mirror repeat = orange
- Genome/null = gray

For many categories, such as repeat families:

- Most categories = gray
- Important enriched categories = blue
- Important depleted categories = red
- Additional highlighted biological classes = green or purple when necessary

Avoid assigning a different bright color to every category.

---

## 6. Scatterplots

For arm length vs spacer length or similar analyses:

- Use small points.
- Use alpha `0.2–0.4` for dense data.
- Remove point borders for very large datasets.
- Use log scales when appropriate.
- Use hexbin or density plots when ordinary scatterplots saturate.

For selected loci such as P1, P3, etc.:

- Use larger opaque points.
- Add a thin dark outline.
- Label only the loci discussed in the text.

---

## 7. Performance plots

For IRF vs DW-IRF:

- DW-IRF = blue
- IRF = gray or orange

For runtime vs distance:

- Prefer line plots over bars.
- Line width around `1.5–2 pt`.
- Use visible markers only when there are relatively few measurements.
- Use a log y-axis when runtime spans orders of magnitude.

The scalability difference should be obvious before reading the caption.

---

## 8. Genome and chromosome plots

For chromosome-wide IR coverage:

- Chromosome/background = light gray
- IR-arm coverage = blue
- Centromeric/satellite context = muted gray or pale secondary color
- Highlighted locus = vermillion if needed

The IR signal should remain the visual foreground.

Avoid giving every annotation track a bright color.

---

## 9. Heatmaps

Use heatmaps only when both axes carry meaningful information.

For enrichment centered around zero:

- Depletion = blue
- Neutral = white or light gray
- Enrichment = red
- Center the scale at zero

For quantities that only increase, use a single-hue sequential palette.

Do not use rainbow heatmaps.

---

## 10. Schematics and algorithm diagrams

For DW-IRF diagrams:

- Genomic sequence = dark gray
- Distance/search window = blue
- Rejected candidates = light gray
- Accepted/final candidate = red or orange only if emphasis is needed
- Arrows = dark gray or black

Avoid:

- gradients
- drop shadows
- 3D effects
- unnecessary decoration

The diagram should explain the algorithm, not decorate it.

---

## 11. Axes and typography

Use the same typography throughout all figures.

| Element | Style |
|---|---|
| Font | Arial or Helvetica |
| Final figure text | 12–14 pt |
| Panel labels | 8 pt bold lowercase: **a, b, c** |
| Axis titles | 12–14 pt |
| Tick labels | 11–13 pt |
| Axis color | Black or near-black |
| Background | White |
| Gridlines | None by default |

Usually remove the top and right plot borders unless they are needed.

---

## 12. Significance annotations

Prefer actual values to star notation.

Use:

- `P = 0.004`
- `empirical P = 0.001`

Avoid excessive:

- `****`
- `NS`
- large significance brackets

For figures with many tests, place full adjusted P-values in the supplementary data or source-data table.

---

## 13. Panel design

Each panel should communicate one main point.

Example for a genome-wide landscape figure:

- **a** chromosome-level IR coverage
- **b** arm-length distribution
- **c** spacer-length distribution
- **d** arm length vs spacer length
- **e** 1-Mb genomic coverage profile
- **f** T2T vs hg38 coverage
- **g** IR vs mirror-repeat coverage

Panel sizes do not need to be identical. Give more space to information-dense panels.

---

## 14. Export rules

Preferred formats:

- Plots and schematics: PDF or SVG
- Raster images: at least 300 dpi
- Color space: RGB
- Keep fonts embedded and editable
- Do not rasterize text

Suggested matplotlib settings:

```python
import matplotlib as mpl

mpl.rcParams["font.family"] = "Arial"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
```

Useful Nature-style target dimensions:

- Single-column figure: ~89 mm wide
- Double-column figure: ~183 mm wide
- Maximum figure height: ~170 mm

---

## 15. Simple rules to remember

1. **Blue = main result, orange = comparison, gray = background/null.**
2. **Red = strong exception or emphasized contrast; green/purple = extra biological categories.**
3. **Opaque = important; transparent = context.**
4. **Use the fewest colors necessary.**
5. **Keep the same color meaning throughout the paper.**
6. **Avoid rainbow palettes, red-green-only comparisons, shadows, and decorative effects.**
7. **Use log axes when genomic quantities span orders of magnitude.**
8. **One main message per panel.**
9. **Observed results should be visually stronger than nulls or controls.**
10. **Use the same font sizes and styling across every figure.**
11. **If removing an element does not reduce understanding, remove it.**

---

## Recommended manuscript identity

Use the following palette consistently across the manuscript:

```python
BLUE = "#3B5FA8"
RED = "#B8333A"
GREEN = "#12BD12"
ORANGE = "#E17D3B"
GRAY = "#6A717E"
PURPLE = "#8B49B6"
```

For most figures, the default visual identity should still be **blue + orange + gray**:

- Blue: IR / main finding / T2T when emphasized
- Orange: mirror repeat / primary comparison / alternate method
- Gray: null / background / secondary reference such as hg38

Use the remaining colors selectively:

- Red: exceptional loci, strong contrasts, depleted or negative categories
- Green: independent biological category or positive subgroup
- Purple: additional biological category when a third distinct class is needed

Do not use all six colors simply because they are available. Most panels should use two or three. If red and green appear together, also distinguish the groups using labels, marker shape, line style, or position rather than color alone.
