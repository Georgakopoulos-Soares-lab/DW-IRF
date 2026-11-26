#!/usr/bin/env python3
"""Genome-wide horizontal tracks for TCGA mutations and repeat coverage."""

from __future__ import annotations

import math
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
EXP = Path(__file__).resolve().parent
RESULTS = EXP / "results"
PLOTS = RESULTS / "plots"
POSTER = Path("poster_diagrams")

INK = "#1F2937"
MUTED = "#556070"
GRID = "#E2E8F0"
AXIS = "#9AA3B2"
BAND = "#F7F9FC"
CENTROMERE = "#D92D20"


def chrom_key(chrom: str) -> tuple[int, str]:
    return (CHROMS.index(chrom), chrom) if chrom in CHROMS else (len(CHROMS), chrom)


def read_sizes(path: Path) -> dict[str, int]:
    sizes = {}
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, size = line.rstrip("\n").split("\t")[:2]
            if chrom in CHROMS:
                sizes[chrom] = int(size)
    return dict(sorted(sizes.items(), key=lambda item: chrom_key(item[0])))


def apply_theme() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 9,
            "axes.titlesize": 11,
            "axes.titleweight": "bold",
            "axes.labelsize": 9,
            "xtick.labelsize": 5.2,
            "ytick.labelsize": 7.5,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.edgecolor": AXIS,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "text.color": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "savefig.dpi": 600,
            "savefig.bbox": "tight",
            "savefig.facecolor": "white",
        }
    )


def active_hor_centers(censat_bed: Path, sizes: dict[str, int]) -> pd.DataFrame:
    rows = []
    with censat_bed.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, start_text, end_text, name, rgb = fields[0], fields[1], fields[2], fields[3], fields[8]
            if chrom not in sizes or not name.startswith("hor_") or rgb != "250,0,0":
                continue
            start = int(start_text)
            end = int(end_text)
            if end > start:
                rows.append((chrom, start, end, end - start))
    if not rows:
        return pd.DataFrame(columns=["chrom", "centromere_position_bp"])
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "length_bp"])
    out = []
    for chrom, group in df.groupby("chrom", sort=False):
        weighted_center = int(
            round((((group["start"] + group["end"]) / 2.0) * group["length_bp"]).sum() / group["length_bp"].sum())
        )
        out.append({"chrom": chrom, "centromere_position_bp": weighted_center})
    return pd.DataFrame(out).sort_values("chrom", key=lambda s: s.map(lambda x: chrom_key(x)[0]))


def hg38_cytoband_centers(cytoband_gz: Path, sizes: dict[str, int]) -> pd.DataFrame:
    rows = []
    with gzip.open(cytoband_gz, "rt") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                continue
            chrom, start_text, end_text, _name, stain = fields[:5]
            if chrom not in sizes or stain != "acen":
                continue
            start = int(start_text)
            end = int(end_text)
            if end > start:
                rows.append((chrom, start, end))
    if not rows:
        return pd.DataFrame(columns=["chrom", "centromere_position_bp"])
    df = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    out = []
    for chrom, group in df.groupby("chrom", sort=False):
        out.append(
            {
                "chrom": chrom,
                "centromere_position_bp": int(round((group["start"].min() + group["end"].max()) / 2.0)),
                "acen_min_start": int(group["start"].min()),
                "acen_max_end": int(group["end"].max()),
                "acen_segments": int(len(group)),
                "method": "midpoint_of_merged_UCSC_hg38_cytoBandIdeo_acen_interval",
            }
        )
    return pd.DataFrame(out).sort_values("chrom", key=lambda s: s.map(lambda x: chrom_key(x)[0]))


def offsets_for(sizes: dict[str, int]) -> tuple[dict[str, int], list[int], list[str], int]:
    offsets = {}
    tick_positions = []
    tick_labels = []
    offset = 0
    for chrom, size in sizes.items():
        offsets[chrom] = offset
        offset += size
        tick_positions.append(offset)
        tick_labels.append(chrom.replace("chr", ""))
    return offsets, tick_positions, tick_labels, offset


def repeat_coverage_bins(repeat_bed: Path, sizes: dict[str, int], bin_size: int) -> pd.DataFrame:
    bin_bp = {
        chrom: np.zeros(int(math.ceil(size / bin_size)), dtype=np.int64)
        for chrom, size in sizes.items()
    }
    with repeat_bed.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start_text, end_text = line.rstrip("\n").split("\t")[:3]
            if chrom not in sizes:
                continue
            start = max(0, min(int(start_text), sizes[chrom]))
            end = max(0, min(int(end_text), sizes[chrom]))
            if end <= start:
                continue
            first = start // bin_size
            last = (end - 1) // bin_size
            for bin_i in range(first, last + 1):
                bs = bin_i * bin_size
                be = min(bs + bin_size, sizes[chrom])
                bin_bp[chrom][bin_i] += max(0, min(end, be) - max(start, bs))
    rows = []
    for chrom, size in sizes.items():
        for bin_i, repeat_bp in enumerate(bin_bp[chrom]):
            start = bin_i * bin_size
            end = min(start + bin_size, size)
            rows.append(
                {
                    "chrom": chrom,
                    "bin_start": start,
                    "bin_end": end,
                    "bin_bp": end - start,
                    "repeat_bp_in_bin": int(repeat_bp),
                    "repeat_fraction": float(repeat_bp) / (end - start),
                }
            )
    return pd.DataFrame(rows)


def mutation_enrichment_bins(mutation_bins: Path, sizes: dict[str, int], bin_size: int) -> pd.DataFrame:
    source = pd.read_csv(mutation_bins, sep="\t")
    counts = {(row.chrom, int(row.bin)): int(row.mutation_events) for row in source.itertuples(index=False)}
    total_events = int(source["mutation_events"].sum())
    genome_bp = sum(sizes.values())
    genome_rate = total_events / genome_bp
    rows = []
    for chrom, size in sizes.items():
        for bin_i in range(int(math.ceil(size / bin_size))):
            start = bin_i * bin_size
            end = min(start + bin_size, size)
            events = counts.get((chrom, bin_i), 0)
            expected = genome_rate * (end - start)
            rows.append(
                {
                    "chrom": chrom,
                    "bin_start": start,
                    "bin_end": end,
                    "bin_bp": end - start,
                    "mutation_events": events,
                    "mutation_events_per_mb": events / ((end - start) / 1_000_000.0),
                    "log2_mutation_density_enrichment": math.log2((events + 0.5) / (expected + 0.5)),
                }
            )
    return pd.DataFrame(rows)


def plot_track(
    bins: pd.DataFrame,
    sizes: dict[str, int],
    y_col: str,
    y_label: str,
    title: str,
    out_name: str,
    line_color: str,
    fill_color: str,
    centromeres: pd.DataFrame | None = None,
    y_zero: bool = False,
) -> None:
    offsets, tick_positions, tick_labels, genome_end = offsets_for(sizes)
    plot_df = bins.copy()
    plot_df["x"] = plot_df.apply(
        lambda row: offsets[row["chrom"]] + (row["bin_start"] + row["bin_end"]) / 2.0,
        axis=1,
    )

    fig, ax = plt.subplots(figsize=(8.2, 2.75), dpi=300)
    for idx, (chrom, chrom_offset) in enumerate(offsets.items()):
        chrom_end = chrom_offset + sizes[chrom]
        if idx % 2 == 0:
            ax.axvspan(chrom_offset, chrom_end, color=BAND, zorder=0)
    if centromeres is not None and not centromeres.empty:
        centers = centromeres.copy()
        centers["x"] = centers.apply(lambda row: offsets[row["chrom"]] + row["centromere_position_bp"], axis=1)
        for i, row in enumerate(centers.itertuples(index=False)):
            ax.axvline(
                row.x,
                color=CENTROMERE,
                linewidth=0.6,
                alpha=0.26,
                label="Centromere" if i == 0 else None,
                zorder=1,
            )
    if y_zero:
        ax.axhline(0, color=AXIS, linewidth=0.7, zorder=2)
    ax.fill_between(plot_df["x"].to_numpy(), plot_df[y_col].to_numpy(), color=fill_color, alpha=0.24, linewidth=0, zorder=3)
    ax.plot(plot_df["x"], plot_df[y_col], color=line_color, linewidth=0.85, zorder=4)
    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels, rotation=0, ha="center", fontname="Arial", fontsize=5.2)
    ax.set_xlim(0, genome_end)
    ax.set_ylabel(y_label, fontname="Arial")
    ax.set_xlabel("Chromosome", fontname="Arial")
    ax.set_title(title, fontname="Arial", loc="center")
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    if centromeres is not None and not centromeres.empty:
        ax.legend(
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.002, 1.0),
            borderaxespad=0,
            prop={"family": "Arial", "size": 7.2},
        )
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color(AXIS)
    ax.spines["bottom"].set_color(AXIS)
    fig.tight_layout()
    PLOTS.mkdir(parents=True, exist_ok=True)
    POSTER.mkdir(parents=True, exist_ok=True)
    for out_dir in (PLOTS, POSTER):
        fig.savefig(out_dir / f"{out_name}.png")
        fig.savefig(out_dir / f"{out_name}.pdf")
    plt.close(fig)


def main() -> int:
    apply_theme()
    bin_size = 1_000_000

    hs1_sizes = read_sizes(Path("data/t2t_hs1/hs1.chrom.sizes.txt"))
    hg38_sizes = read_sizes(Path("data/hg38/hg38.chrom.sizes"))
    censat = active_hor_centers(Path("data/t2t_hs1/annotations/chm13v2.0_censat_v2.0.bed"), hs1_sizes)
    hg38_centromeres = hg38_cytoband_centers(Path("data/hg38/annotations/cytoBandIdeo.txt.gz"), hg38_sizes)
    hg38_centromeres.to_csv(RESULTS / "hg38_cytoband_acen_centromere_positions.tsv", sep="\t", index=False)

    repeat_bins = repeat_coverage_bins(RESULTS / "annotations/hs1.repeat_any.bed", hs1_sizes, bin_size)
    repeat_bins.to_csv(RESULTS / "hs1_repeat_any_1mb_coverage.tsv", sep="\t", index=False)
    plot_track(
        repeat_bins.assign(repeat_pct=lambda df: df["repeat_fraction"] * 100.0),
        hs1_sizes,
        y_col="repeat_pct",
        y_label="Repeat coverage (%)",
        title="Genome-wide RepeatMasker coverage with centromeres",
        out_name="t2t_repeatmasker_coverage_centromeres",
        line_color="#2E7D6B",
        fill_color="#A8D5BA",
        centromeres=censat,
    )

    mutation_bins = mutation_enrichment_bins(RESULTS / "tcga_mutation_1mb_bins.tsv", hg38_sizes, bin_size)
    mutation_bins["mutation_events_per_mb_millions"] = mutation_bins["mutation_events_per_mb"] / 1_000_000.0
    mutation_bins.to_csv(RESULTS / "tcga_mutation_1mb_density_enrichment.tsv", sep="\t", index=False)
    plot_track(
        mutation_bins,
        hg38_sizes,
        y_col="mutation_events_per_mb_millions",
        y_label="Mutation events per Mb (millions)",
        title="Genome-wide TCGA mutation density",
        out_name="tcga_mutation_density_genomewide",
        line_color="#B85450",
        fill_color="#F2B8A2",
        centromeres=hg38_centromeres,
        y_zero=False,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
