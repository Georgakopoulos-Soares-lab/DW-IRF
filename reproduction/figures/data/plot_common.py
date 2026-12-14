#!/usr/bin/env python3
"""Shared publication plotting helpers for the paper-data bundles."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

# Keep Matplotlib/font caches out of the repository and avoid depending on a
# writable home directory when figures are regenerated on a cluster node.
os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "repeat_finder_matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(Path(tempfile.gettempdir()) / "repeat_finder_cache"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Manuscript color language from IR_Figure_Design_Guide.md.
BLUE = "#4F6FAF"        # main result / IR / emphasized T2T
RED = "#C42129D7"         # strong exception / emphasized contrast
GREEN = "#12BD12"       # independent positive category
ORANGE = "#E17D3B"      # primary comparison / alternative method
GRAY = "#6A717E"        # null, background, secondary reference
PURPLE = "#8B49B6"      # additional biological category
NEAR_BLACK = "#222222"  # text, axes, reference lines
LIGHT_GRAY = "#D8DADF"  # null interval shading / chromosome background

MAIN_ALPHA = 0.9
OVERLAY_ALPHA = 0.5
DENSE_ALPHA = 0.3
BACKGROUND_ALPHA = 0.22
INTERVAL_ALPHA = 0.2

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

# Event relationships used consistently in CNA, SV, and inversion comparisons.
BREAKPOINT_CATEGORY_METRICS = [
    "any_arm_breakpoint",
    "both_breakpoints_in_arms_without_same_ir_pair",
    "same_ir_paired_arm_breakpoint",
]
BREAKPOINT_CATEGORY_TICKLABELS = [
    "Any IR,\nany arm",
    "Both breakpoints in arms,\nno same-IR pair",
    "Same IR,\nopposite arms",
]
BREAKPOINT_CATEGORY_NOTE = (
    "Any-arm includes both other categories. Middle and right categories do not overlap."
)


def setup() -> None:
    """Apply the shared IR manuscript figure style."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 13,
            "text.color": NEAR_BLACK,
            "axes.titlesize": 14,
            "axes.labelsize": 13,
            "axes.edgecolor": NEAR_BLACK,
            "axes.labelcolor": NEAR_BLACK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": False,
            "axes.linewidth": 0.7,
            "xtick.color": NEAR_BLACK,
            "ytick.color": NEAR_BLACK,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "xtick.major.size": 2.5,
            "ytick.major.size": 2.5,
            "lines.linewidth": 1.6,
            "lines.markersize": 3.5,
            "legend.frameon": False,
            "legend.fontsize": 12,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def require_finite(df: pd.DataFrame, columns: list[str], context: str) -> None:
    """Fail loudly when a plot selection is empty or contains missing values."""
    if df.empty:
        raise ValueError(f"{context}: plot selection is empty")
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"{context}: missing columns {missing}")
    values = df[columns].apply(pd.to_numeric, errors="coerce").to_numpy()
    if not np.isfinite(values).all():
        raise ValueError(f"{context}: non-finite values in {columns}")


def save(
    fig: plt.Figure,
    out_dir: Path,
    stem: str,
    *,
    layout_rect: tuple[float, float, float, float] | None = None,
) -> None:
    """Save an editable PDF and a publication-quality 300-DPI PNG."""
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout(rect=layout_rect)
    fig.savefig(out_dir / f"{stem}.pdf")
    fig.savefig(out_dir / f"{stem}.png", dpi=300)
    plt.close(fig)


def panel_label(ax, label: str, x: float = -0.12, y: float = 1.03) -> None:
    """Add an 8-pt bold lowercase panel label."""
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=8,
        fontweight="bold",
        color=NEAR_BLACK,
    )


def plot_breakpoint_category_enrichment(data_dir: Path, out_dir: Path, title: str) -> None:
    """Plot enrichment CIs separately from fixed observed-percentage panels."""
    part = read(data_dir / 'breakpoint_categories.tsv').set_index('metric').loc[BREAKPOINT_CATEGORY_METRICS]
    require_finite(part.reset_index(), ['observed_to_expected_ratio', 'ratio_ci95_low', 'ratio_ci95_high'], title)
    x = np.arange(3)
    point = part.observed_to_expected_ratio.to_numpy()
    low, high = part.ratio_ci95_low.to_numpy(), part.ratio_ci95_high.to_numpy()
    assert np.all(low <= high) and np.all(low > 0)
    fig, ax = plt.subplots(figsize=(8.4, 5.3))
    ax.bar(x, point, width=.58, color=BLUE, zorder=2)
    ax.vlines(x, low, high, color=NEAR_BLACK, linewidth=1.2, zorder=4)
    ax.hlines(low, x-.055, x+.055, color=NEAR_BLACK, linewidth=1.2, zorder=4)
    ax.hlines(high, x-.055, x+.055, color=NEAR_BLACK, linewidth=1.2, zorder=4)
    ax.axhline(1, color=GRAY, linewidth=.8, linestyle='--')
    logarithmic = high.max() / low.min() > 20
    if logarithmic:
        ax.set_yscale('log')
        ax.set_ylim(min(low.min(), 1)*.75, high.max()*2.4)
    else:
        ax.set_ylim(0, max(high.max(), 1)*1.28)
    for i, (value, lo, hi) in enumerate(zip(point, low, high)):
        y = hi*1.12 if logarithmic else hi+max(high.max(), 1)*.04
        ax.text(i, y, f'{value:.2f}×\n[{lo:.2f}, {hi:.2f}]', ha='center', va='bottom', fontsize=9)
    ax.set(title=title, ylabel='Observed / circular-null mean',
           xticks=x, xticklabels=BREAKPOINT_CATEGORY_TICKLABELS, xlim=(-.5, 2.5))
    ax.tick_params(axis='x', labelsize=10)
    unit = str(part.ratio_bootstrap_unit.iloc[0]).split(';')[0]
    fig.text(.5, .045, BREAKPOINT_CATEGORY_NOTE, ha='center', fontsize=7)
    fig.text(.5, .01, f'Whiskers and brackets: 95% {unit}-bootstrap CI for enrichment, conditional on the fixed circular-null mean.', ha='center', fontsize=7)
    save(fig, out_dir, 'breakpoint_category_enrichment', layout_rect=(0, .085, 1, 1))


def reference_line(ax, orientation: str, value: float = 0.0, **kwargs) -> None:
    """Draw a restrained near-black horizontal or vertical reference line."""
    defaults = {"color": NEAR_BLACK, "linewidth": 0.7, "linestyle": "--", "alpha": 1.0}
    defaults.update(kwargs)
    if orientation == "h":
        ax.axhline(value, **defaults)
    elif orientation == "v":
        ax.axvline(value, **defaults)
    else:
        raise ValueError("orientation must be 'h' or 'v'")


def annotate_bars(ax, bars, fmt: str = ".2f", scale: float = 1.0) -> None:
    for bar in bars:
        value = bar.get_height() * scale
        ax.annotate(
            format(value, fmt),
            (bar.get_x() + bar.get_width() / 2, bar.get_height()),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=6,
            color=NEAR_BLACK,
        )


setup()
