"""Shared manuscript figure styling for DW-IRF analyses."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt


COLORS = {
    "ink": "#1F2937",
    "muted_text": "#556070",
    "axis": "#9AA3B2",
    "grid": "#E2E8F0",
    "background": "#FFFFFF",
    "panel_band": "#F7F9FC",
    "ir_blue": "#4E79A7",
    "intergenic_green": "#59A14F",
    "repeat_teal": "#2E7D6B",
    "mutation_red": "#B85450",
    "runtime_amber": "#D28E2F",
    "comparator_purple": "#8064A2",
    "depletion_gray_green": "#8FA097",
    "centromere_red": "#D92D20",
}

FONT_FAMILY = "Arial"

FIGURE_WIDTHS = {
    "single": 3.35,
    "medium": 5.0,
    "double": 7.0,
}


def apply_paper_theme() -> None:
    """Apply shared matplotlib settings for final manuscript figures."""
    plt.rcParams.update(
        {
            "font.family": FONT_FAMILY,
            "font.size": 8.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.0,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "figure.facecolor": COLORS["background"],
            "axes.facecolor": COLORS["background"],
            "axes.edgecolor": COLORS["axis"],
            "axes.labelcolor": COLORS["ink"],
            "axes.titlecolor": COLORS["ink"],
            "text.color": COLORS["ink"],
            "xtick.color": COLORS["muted_text"],
            "ytick.color": COLORS["muted_text"],
            "savefig.dpi": 600,
            "savefig.bbox": "tight",
            "savefig.facecolor": COLORS["background"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def clean_axes(ax, *, grid_axis: str | None = None) -> None:
    """Use the shared light-axis style on a matplotlib Axes."""
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color(COLORS["axis"])
    ax.spines["bottom"].set_color(COLORS["axis"])
    ax.tick_params(color=COLORS["axis"], labelcolor=COLORS["muted_text"])
    if grid_axis:
        ax.grid(axis=grid_axis, color=COLORS["grid"], linewidth=0.55)
        ax.set_axisbelow(True)


def save_figure(fig, out_stem: Path) -> None:
    """Save a manuscript figure as PDF and 600 dpi PNG."""
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_stem.with_suffix(".pdf"))
    fig.savefig(out_stem.with_suffix(".png"), dpi=600)
