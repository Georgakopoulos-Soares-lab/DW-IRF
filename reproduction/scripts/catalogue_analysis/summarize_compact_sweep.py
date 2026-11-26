#!/usr/bin/env python3
"""Summarize compact DW-IRF chromosome sweep outputs.

The script expects the staged compact tree layout:
  ROOT/dup_cache_only/chrN/tables/all_arm1000_contained_filtered_compact.tsv

It writes TSV summaries with arm/spacer quantiles, chromosome coverage from
the merged union of IR arms only, optional genic coverage, and IGV-ready BEDs
for those merged arm-union intervals.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean


CHROMS = [
    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9",
    "chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17",
    "chr18", "chr19", "chr20", "chr21", "chr22", "chrX", "chrY", "chrM",
]


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open(newline="")


def read_chrom_sizes(path: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, size = line.rstrip("\n").split("\t")[:2]
            sizes[chrom] = int(size)
    return sizes


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals.sort()
    merged = [intervals[0]]
    for start, end in intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def interval_bp(intervals: list[tuple[int, int]]) -> int:
    return sum(max(0, end - start) for start, end in intervals)


def intersect_bp(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> int:
    i = j = total = 0
    while i < len(a) and j < len(b):
        start = max(a[i][0], b[j][0])
        end = min(a[i][1], b[j][1])
        if start < end:
            total += end - start
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def percentile(values: list[float], q: float) -> float:
    if not values:
        return float("nan")
    vals = sorted(values)
    pos = (len(vals) - 1) * q
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return vals[lo]
    return vals[lo] * (hi - pos) + vals[hi] * (pos - lo)


def read_gene_bed(path: Path | None) -> dict[str, list[tuple[int, int]]]:
    genes: dict[str, list[tuple[int, int]]] = defaultdict(list)
    if path is None:
        return genes
    with open_text(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            try:
                chrom = parts[0]
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                continue
            if start < end:
                genes[chrom].append((start, end))
    return {chrom: merge_intervals(vals) for chrom, vals in genes.items()}


def nice_num(v: float) -> str:
    if math.isnan(v):
        return "NA"
    if abs(v) >= 1_000_000:
        return f"{v / 1_000_000:.3g}M"
    if abs(v) >= 1_000:
        return f"{v / 1_000:.3g}k"
    return f"{v:.3g}"


def stat_or_na(values: list[float], q: float | None = None) -> str:
    if not values:
        return "NA"
    value = percentile(values, q) if q is not None else mean(values)
    return f"{value:.3f}"


def log_ticks(vmin: float, vmax: float) -> list[float]:
    vmin = max(vmin, 1)
    if vmax < vmin:
        vmax = vmin
    ticks: list[float] = []
    for exp in range(math.floor(math.log10(vmin)), math.ceil(math.log10(vmax)) + 1):
        for mult in (1, 2, 5):
            val = mult * (10 ** exp)
            if vmin <= val <= vmax:
                ticks.append(float(val))
    return ticks


def histogram(values: list[float], bins: int = 36) -> tuple[list[float], list[int]]:
    vals = [v for v in values if v > 0]
    if not vals:
        return [1, 10], [0]
    lo = math.floor(math.log10(max(1, min(vals))))
    hi = math.ceil(math.log10(max(vals)))
    if lo == hi:
        hi += 1
    edges = [10 ** (lo + (hi - lo) * i / bins) for i in range(bins + 1)]
    counts = [0] * bins
    for val in vals:
        idx = min(bins - 1, max(0, int((math.log10(val) - lo) / (hi - lo) * bins)))
        counts[idx] += 1
    return edges, counts


def write_svg(chrom: str, rows: list[dict[str, float]], out_path: Path) -> None:
    width, height = 1280, 880
    pad = 72
    panel_gap = 60
    top = 82
    bottom = 72
    dot_w = 560
    hist_w = 260
    panel_h = height - top - bottom
    x0 = pad
    x1 = x0 + dot_w + panel_gap
    x2 = x1 + hist_w + panel_gap

    spacers = [r["spacer"] + 1 for r in rows]
    arms = [r["arm"] for r in rows]
    xmin, xmax = 1.0, 10 ** math.ceil(math.log10(max(spacers) if spacers else 10))
    ymin = 10 ** math.floor(math.log10(max(1, min(arms) if arms else 1)))
    ymax = 10 ** math.ceil(math.log10(max(arms) if arms else 10))

    def sx(v: float) -> float:
        return x0 + (math.log10(max(v, 1)) - math.log10(xmin)) / (math.log10(xmax) - math.log10(xmin)) * dot_w

    def sy(v: float) -> float:
        return top + (math.log10(ymax) - math.log10(max(v, 1))) / (math.log10(ymax) - math.log10(ymin)) * panel_h

    arm_edges, arm_counts = histogram(arms)
    spacer_edges, spacer_counts = histogram(spacers)
    max_arm_count = max(arm_counts) if arm_counts else 1
    max_spacer_count = max(spacer_counts) if spacer_counts else 1

    def hy_arm(v: float) -> float:
        return top + (math.log10(max(arm_edges[-1], 10)) - math.log10(max(v, 1))) / (
            math.log10(max(arm_edges[-1], 10)) - math.log10(max(arm_edges[0], 1))
        ) * panel_h

    def hy_spacer(v: float) -> float:
        return top + (math.log10(max(spacer_edges[-1], 10)) - math.log10(max(v, 1))) / (
            math.log10(max(spacer_edges[-1], 10)) - math.log10(max(spacer_edges[0], 1))
        ) * panel_h

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>text{font-family:Arial,Helvetica,sans-serif;fill:#202124}.title{font-size:23px;font-weight:700}.axis{font-size:13px}.tick{font-size:11px;fill:#555}.small{font-size:12px;fill:#444}</style>',
        f'<text class="title" x="{pad}" y="38">{html.escape(chrom)} compact full-sweep IR summary</text>',
        f'<text class="small" x="{pad}" y="60">Retained final IRs, arm length >= 1 kb; log scales; n={len(rows):,}</text>',
    ]
    # Dot grid.
    for v in log_ticks(xmin, xmax):
        x = sx(v)
        major = abs(math.log10(v) - round(math.log10(v))) < 1e-9
        parts.append(f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{top+panel_h}" stroke="#ddd" stroke-width="{1 if major else 0.5}"/>')
        if major:
            parts.append(f'<text class="tick" x="{x:.2f}" y="{top+panel_h+18}" text-anchor="middle">{nice_num(v)}</text>')
    for v in log_ticks(ymin, ymax):
        y = sy(v)
        major = abs(math.log10(v) - round(math.log10(v))) < 1e-9
        parts.append(f'<line x1="{x0}" y1="{y:.2f}" x2="{x0+dot_w}" y2="{y:.2f}" stroke="#ddd" stroke-width="{1 if major else 0.5}"/>')
        if major:
            parts.append(f'<text class="tick" x="{x0-8}" y="{y+4:.2f}" text-anchor="end">{nice_num(v)}</text>')
    parts.append(f'<rect x="{x0}" y="{top}" width="{dot_w}" height="{panel_h}" fill="none" stroke="#222"/>')
    parts.append(f'<text class="axis" x="{x0 + dot_w/2}" y="{height-26}" text-anchor="middle">Spacer length + 1 bp</text>')
    parts.append(f'<text class="axis" x="24" y="{top+panel_h/2}" transform="rotate(-90 24 {top+panel_h/2})" text-anchor="middle">Arm length bp</text>')
    parts.append('<g fill="#1f77b4" opacity="0.38">')
    for row in rows:
        parts.append(f'<circle cx="{sx(row["spacer"] + 1):.2f}" cy="{sy(row["arm"]):.2f}" r="1.65"/>')
    parts.append("</g>")

    # Arm histogram.
    parts.append(f'<text class="axis" x="{x1}" y="{top-16}" font-weight="700">Arm length histogram</text>')
    parts.append(f'<rect x="{x1}" y="{top}" width="{hist_w}" height="{panel_h}" fill="none" stroke="#222"/>')
    for edge0, edge1, count in zip(arm_edges[:-1], arm_edges[1:], arm_counts):
        y_top = hy_arm(edge1)
        y_bot = hy_arm(edge0)
        bw = (count / max_arm_count) * hist_w if max_arm_count else 0
        parts.append(f'<rect x="{x1}" y="{y_top:.2f}" width="{bw:.2f}" height="{max(1, y_bot-y_top):.2f}" fill="#4e79a7" opacity="0.75"/>')
    for v in log_ticks(arm_edges[0], arm_edges[-1]):
        y = hy_arm(v)
        major = abs(math.log10(v) - round(math.log10(v))) < 1e-9
        if major:
            parts.append(f'<text class="tick" x="{x1-8}" y="{y+4:.2f}" text-anchor="end">{nice_num(v)}</text>')
            parts.append(f'<line x1="{x1}" y1="{y:.2f}" x2="{x1+hist_w}" y2="{y:.2f}" stroke="#ddd"/>')
    parts.append(f'<text class="axis" x="{x1 + hist_w/2}" y="{height-26}" text-anchor="middle">Count</text>')

    # Spacer histogram.
    parts.append(f'<text class="axis" x="{x2}" y="{top-16}" font-weight="700">Spacer length histogram</text>')
    parts.append(f'<rect x="{x2}" y="{top}" width="{hist_w}" height="{panel_h}" fill="none" stroke="#222"/>')
    for edge0, edge1, count in zip(spacer_edges[:-1], spacer_edges[1:], spacer_counts):
        y_top = hy_spacer(edge1)
        y_bot = hy_spacer(edge0)
        bw = (count / max_spacer_count) * hist_w if max_spacer_count else 0
        parts.append(f'<rect x="{x2}" y="{y_top:.2f}" width="{bw:.2f}" height="{max(1, y_bot-y_top):.2f}" fill="#f28e2b" opacity="0.78"/>')
    for v in log_ticks(spacer_edges[0], spacer_edges[-1]):
        y = hy_spacer(v)
        major = abs(math.log10(v) - round(math.log10(v))) < 1e-9
        if major:
            parts.append(f'<text class="tick" x="{x2-8}" y="{y+4:.2f}" text-anchor="end">{nice_num(v)}</text>')
            parts.append(f'<line x1="{x2}" y1="{y:.2f}" x2="{x2+hist_w}" y2="{y:.2f}" stroke="#ddd"/>')
    parts.append(f'<text class="axis" x="{x2 + hist_w/2}" y="{height-26}" text-anchor="middle">Count</text>')
    parts.append("</svg>")
    out_path.write_text("\n".join(parts))


def read_calls(path: Path) -> tuple[list[dict[str, float]], list[tuple[int, int]]]:
    rows: list[dict[str, float]] = []
    arm_intervals: list[tuple[int, int]] = []
    with open_text(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for record in reader:
            try:
                left_start = int(float(record["left_start"]))
                left_end = int(float(record["left_end"]))
                right_start = int(float(record["right_start"]))
                right_end = int(float(record["right_end"]))
                arm = float(record.get("mean_arm_len") or record.get("arm_length") or record.get("min_arm_len"))
                spacer = float(record.get("spacer_len") or record.get("spacer_length"))
            except (KeyError, TypeError, ValueError):
                continue
            rows.append({"arm": arm, "spacer": spacer})
            # DW-IRF reports 1-based inclusive coordinates. BED/coverage math
            # here uses 0-based half-open intervals.
            arm_intervals.append((max(0, left_start - 1), left_end))
            arm_intervals.append((max(0, right_start - 1), right_end))
    return rows, merge_intervals(arm_intervals)


def write_bed(chrom: str, intervals: list[tuple[int, int]], path: Path) -> None:
    with path.open("w", newline="") as f:
        for idx, (start, end) in enumerate(intervals, start=1):
            if start < end:
                f.write(f"{chrom}\t{start}\t{end}\t{chrom}_IR_arm_union_{idx:06d}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--chrom-sizes", type=Path, required=True)
    parser.add_argument("--gene-bed", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    bed_dir = args.outdir / "arm_union_bed"
    bed_dir.mkdir(exist_ok=True)
    sizes = read_chrom_sizes(args.chrom_sizes)
    genes = read_gene_bed(args.gene_bed)

    summary_path = args.outdir / "chromosome_ir_summary.tsv"
    combined_bed_path = bed_dir / "all_completed_chromosomes_ir_arm_union.bed"
    manifest_path = bed_dir / "arm_union_bed_manifest.tsv"
    combined_bed_path.write_text("")
    with summary_path.open("w", newline="") as f:
        fields = [
            "chrom", "status", "n_retained_calls", "chrom_size_bp",
            "arm_p50", "arm_p90", "arm_p99", "arm_max", "arm_mean",
            "spacer_p50", "spacer_p90", "spacer_p99", "spacer_max", "spacer_mean",
            "ir_arm_union_bp_excluding_spacers",
            "ir_arm_union_pct_chr_excluding_spacers",
            "arm_union_bed",
            "genic_bp",
            "ir_arm_genic_overlap_bp_excluding_spacers",
            "ir_arm_pct_genic_covered_excluding_spacers",
            "genic_coverage_enrichment_vs_chrom_arm_coverage",
            "dotplot_png",
            "arm_histogram_png",
            "spacer_histogram_png",
        ]
        writer = csv.DictWriter(f, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        manifest_rows = []
        for chrom in CHROMS:
            call_path = args.root / "dup_cache_only" / chrom / "tables" / "all_arm1000_contained_filtered_compact.tsv"
            if not call_path.exists():
                writer.writerow({"chrom": chrom, "status": "missing"})
                continue
            rows, arm_union = read_calls(call_path)
            chrom_size = sizes.get(chrom, 0)
            gene_union = genes.get(chrom, [])
            genic_bp = interval_bp(gene_union)
            arm_genic = intersect_bp(arm_union, gene_union) if gene_union else 0
            arm_bp = interval_bp(arm_union)
            arms = [r["arm"] for r in rows]
            spacers = [r["spacer"] for r in rows]
            bed_path = bed_dir / f"{chrom}_ir_arm_union.bed"
            write_bed(chrom, arm_union, bed_path)
            with combined_bed_path.open("a", newline="") as combined:
                for start, end in arm_union:
                    if start < end:
                        combined.write(f"{chrom}\t{start}\t{end}\t{chrom}_IR_arm_union\n")
            manifest_rows.append({
                "chrom": chrom,
                "arm_union_bed": str(bed_path),
                "n_arm_union_intervals": len(arm_union),
                "arm_union_bp_excluding_spacers": arm_bp,
            })
            chr_arm_frac = arm_bp / chrom_size if chrom_size else float("nan")
            gene_arm_frac = arm_genic / genic_bp if genic_bp else float("nan")
            png_dir = args.outdir / "plots_png"
            writer.writerow({
                "chrom": chrom,
                "status": "ok",
                "n_retained_calls": len(rows),
                "chrom_size_bp": chrom_size or "NA",
                "arm_p50": stat_or_na(arms, 0.50),
                "arm_p90": stat_or_na(arms, 0.90),
                "arm_p99": stat_or_na(arms, 0.99),
                "arm_max": f"{max(arms):.3f}" if arms else "NA",
                "arm_mean": stat_or_na(arms),
                "spacer_p50": stat_or_na(spacers, 0.50),
                "spacer_p90": stat_or_na(spacers, 0.90),
                "spacer_p99": stat_or_na(spacers, 0.99),
                "spacer_max": f"{max(spacers):.3f}" if spacers else "NA",
                "spacer_mean": stat_or_na(spacers),
                "ir_arm_union_bp_excluding_spacers": arm_bp,
                "ir_arm_union_pct_chr_excluding_spacers": f"{100 * chr_arm_frac:.6f}" if chrom_size else "NA",
                "arm_union_bed": str(bed_path),
                "genic_bp": genic_bp if genic_bp else "NA",
                "ir_arm_genic_overlap_bp_excluding_spacers": arm_genic if genic_bp else "NA",
                "ir_arm_pct_genic_covered_excluding_spacers": f"{100 * gene_arm_frac:.6f}" if genic_bp else "NA",
                "genic_coverage_enrichment_vs_chrom_arm_coverage": f"{gene_arm_frac / chr_arm_frac:.6f}" if genic_bp and chr_arm_frac > 0 else "NA",
                "dotplot_png": str(png_dir / f"{chrom}_spacer_vs_arm_dotplot.png"),
                "arm_histogram_png": str(png_dir / f"{chrom}_arm_length_histogram.png"),
                "spacer_histogram_png": str(png_dir / f"{chrom}_spacer_length_histogram.png"),
            })
    with manifest_path.open("w", newline="") as mf:
        manifest_fields = ["chrom", "arm_union_bed", "n_arm_union_intervals", "arm_union_bp_excluding_spacers"]
        manifest_writer = csv.DictWriter(mf, delimiter="\t", fieldnames=manifest_fields)
        manifest_writer.writeheader()
        manifest_writer.writerows(manifest_rows)
    print(summary_path)
    print(bed_dir)


if __name__ == "__main__":
    main()
