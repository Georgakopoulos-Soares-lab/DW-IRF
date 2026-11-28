#!/usr/bin/env python3
"""Plot curated chrY IR recovery and HPRC P1 orientation support."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, GRAY, ORANGE, RED, read, require_finite, save, plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"
ORDER = ["P1", "P2", "P3", "IR2", "P4", "P5", "P6", "P7", "P8", "IR4", "IR1", "IR3"]


def main() -> None:
    t2t = read(DATA / "curated_ir_recovery.tsv").set_index("official_ir_id").reindex(ORDER).reset_index()
    hg38 = read(DATA / "curated_ir_hg38_recovery.tsv").set_index("official_ir_id").reindex(ORDER).reset_index()
    t2t["mean_arm_recovery_pct"] = (
        t2t.top_ir_union_coverage_left_arm_pct + t2t.top_ir_union_coverage_right_arm_pct
    ) / 2
    if "top_ir_union_coverage_mean_arm_pct" in hg38.columns:
        hg38["mean_arm_recovery_pct"] = hg38.top_ir_union_coverage_mean_arm_pct
    else:
        hg38["mean_arm_recovery_pct"] = (
            hg38.top_ir_union_coverage_left_arm_pct + hg38.top_ir_union_coverage_right_arm_pct
        ) / 2
    require_finite(
        t2t,
        ["mean_arm_recovery_pct"],
        "T2T curated chrY IR recovery",
    )
    require_finite(
        hg38,
        ["mean_arm_recovery_pct"],
        "hg38 curated chrY IR recovery",
    )

    y = np.arange(len(t2t))
    fig, ax = plt.subplots(figsize=(5.0, 5.6))
    height = 0.34
    hg38_bars = ax.barh(y - height / 2, hg38.mean_arm_recovery_pct, height, color=BLUE, label="hg38")
    t2t_colors = [RED if ir_id == "P1" else GRAY for ir_id in t2t.official_ir_id]
    t2t_bars = ax.barh(y + height / 2, t2t.mean_arm_recovery_pct, height, color=t2t_colors, label="T2T")
    ax.axvline(80, color=GRAY, linestyle="--", linewidth=0.8, alpha=0.7)
    ax.set(
        title="Curated chrY inverted-repeat recovery",
        xlabel="Mean curated-arm union recovered (%)",
        yticks=y,
        yticklabels=t2t.official_ir_id,
        xlim=(0, 108),
        ylim=(-0.6, len(t2t) + 0.35),
    )
    ax.legend(
        handles=[
            Patch(facecolor=BLUE, label="hg38"),
            Patch(facecolor=GRAY, label="T2T"),
            Patch(facecolor=RED, label="T2T P1"),
        ],
        fontsize=7,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.995),
        bbox_transform=ax.transAxes,
        ncol=3,
        columnspacing=1.2,
        handlelength=1.4,
    )
    for bars in (hg38_bars, t2t_bars):
        for bar in bars:
            ax.text(
                bar.get_width() + 1,
                bar.get_y() + bar.get_height() / 2,
                f"{bar.get_width():.1f}",
                va="center",
                fontsize=6,
            )
    save(fig, OUT, "curated_ir_recovery")

    # Count only samples with a conclusive P1 orientation classification.
    hprc = read(DATA / "hprc_p1_orientation_support.tsv")
    expected_classes = ["IR", "DR"]
    if hprc.support_class.tolist() != expected_classes:
        raise ValueError(
            "HPRC P1 orientation support: expected exactly one IR row and one DR row"
        )
    require_finite(hprc, ["sample_count"], "HPRC P1 orientation support")
    counts = hprc.sample_count.astype(int)
    conclusive_n = int(counts.sum())

    fig, ax = plt.subplots(figsize=(4.8, 4.3))
    bars = ax.bar(hprc.support_class, counts, color=[BLUE, ORANGE], width=0.62)
    ax.set(
        title="HPRC chrY P1 orientation support",
        xlabel="P1 orientation",
        ylabel="Samples",
        ylim=(0, max(counts) * 1.18),
    )
    ax.text(
        0.5,
        0.98,
        f"Conclusive samples only (n={conclusive_n})",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=8,
    )
    ax.set_yticks(np.arange(0, max(counts) + 1, 5))
    for bar, count in zip(bars, counts):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            count + 0.5,
            f"{count}",
            ha="center",
            va="bottom",
            fontsize=9,
        )
    save(fig, OUT, "hprc_p1_orientation_support")


if __name__ == "__main__":
    main()
