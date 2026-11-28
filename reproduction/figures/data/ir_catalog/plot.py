#!/usr/bin/env python3
"""Plot chromosome-level size and call-count summaries of the CHM13v2 IR catalogue."""

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_common import BLUE, CHROMS, ORANGE, RED, read, require_finite, save, plt

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "plots"


def main() -> None:
    data = read(DATA / "chromosome_summary.tsv").set_index("chrom").reindex(CHROMS).reset_index()
    require_finite(data, ["n_retained_calls", "arm_p50", "spacer_p50"], "CHM13v2 IR catalogue summary")
    x = np.arange(len(data))
    labels = [chrom.replace("chr", "") for chrom in data.chrom]
    fig, axes = plt.subplots(3, 1, figsize=(10.8, 8.0), sharex=True)
    axes[0].bar(x, data.n_retained_calls/1e6, color=BLUE)
    axes[0].set_ylabel("Retained calls (millions)")
    axes[1].bar(x, data.arm_p50/1e3, color=ORANGE)
    axes[1].set_ylabel("Median arm length (kb)")
    axes[2].bar(x, data.spacer_p50/1e6, color=RED)
    axes[2].set(ylabel="Median spacer length (Mb)", xlabel="Chromosome",
                xticks=x, xticklabels=labels)
    save(fig, OUT, "chromosome_catalog_summary")


if __name__ == "__main__":
    main()
