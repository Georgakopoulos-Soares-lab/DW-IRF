#!/usr/bin/env python3
"""Create compact diagnostic plots for the CNA breakpoint/IR enrichment run."""

from __future__ import annotations

import argparse
import csv
import math
import html
from collections import defaultdict
from pathlib import Path


LENGTH_ORDER = ["lt_100kb", "100kb_1Mb", "1Mb_10Mb", "10Mb_50Mb", "gt_50Mb"]
DIST_ORDER = ["inside_arm", "0_1kb", "1_10kb", "10_50kb", "50_100kb"]
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fnum(value: str) -> float:
    try:
        return float(value)
    except Exception:
        return math.nan


def ratio(row: dict[str, str]) -> float:
    if "observed_to_expected_ratio" in row:
        direct = fnum(row["observed_to_expected_ratio"])
        if direct == direct:
            return direct
    obs = fnum(row.get("observed_fraction", row.get("observed_value", "nan")))
    exp = fnum(row.get("null_mean", "nan"))
    if not exp or exp != exp:
        return math.nan
    return obs / exp


def savefig(fig, out: Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out, dpi=180)


def svg_doc(width: int, height: int, body: str) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">\n'
        '<rect width="100%" height="100%" fill="white"/>\n'
        f"{body}\n</svg>\n"
    )


def text(x: float, y: float, label: object, size: int = 11, anchor: str = "middle", rotate: int = 0) -> str:
    value = html.escape(str(label))
    transform = f' transform="rotate({rotate} {x:.2f} {y:.2f})"' if rotate else ""
    return f'<text x="{x:.2f}" y="{y:.2f}" font-family="Arial, sans-serif" font-size="{size}" text-anchor="{anchor}" fill="#222"{transform}>{value}</text>'


def line(x1: float, y1: float, x2: float, y2: float, color: str = "#444", width: float = 1.0) -> str:
    return f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{width}"/>'


def rect(x: float, y: float, width: float, height: float, color: str) -> str:
    return f'<rect x="{x:.2f}" y="{y:.2f}" width="{width:.2f}" height="{height:.2f}" fill="{color}"/>'


def polyline(points: list[tuple[float, float]], color: str) -> str:
    coords = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
    return f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="2"/>'


def circle(x: float, y: float, color: str) -> str:
    return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3" fill="{color}"/>'


def finite_max(values: list[float], default: float = 1.0) -> float:
    vals = [v for v in values if v == v and v >= 0]
    if not vals:
        return default
    return max(default, max(vals) * 1.15)


def write_svg(path: Path, body: str, width: int = 900, height: int = 520) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(svg_doc(width, height, body))


def plot_relationships_svg(exp_dir: Path) -> None:
    rows = []
    for filename, metric, label in [
        ("breakpoint_arm_enrichment.tsv", "any_arm_breakpoint", "any arm"),
        ("single_arm_breakpoint_enrichment.tsv", "single_arm_breakpoint_outside_same_ir", "single arm"),
        ("paired_arm_breakpoint_enrichment.tsv", "same_ir_paired_arm_breakpoint", "paired arms"),
    ]:
        for row in read_tsv(exp_dir / "results" / filename):
            if row["null_model"] == "circular_shift_null" and row["cna_type"] == "all" and row["length_stratum"] == "all_lengths" and row["metric"] == metric:
                rows.append((label, fnum(row["observed_fraction"]), fnum(row["null_mean"]), ratio(row)))
    if not rows:
        return
    left, top, plot_w, plot_h = 85, 60, 720, 340
    ymax = finite_max([v for row in rows for v in row[1:3]])
    parts = [text(450, 28, "Breakpoint-IR relationship enrichment", 16), line(left, top, left, top + plot_h), line(left, top + plot_h, left + plot_w, top + plot_h)]
    bar_w = 42
    for i, (label, obs, exp, rat) in enumerate(rows):
        cx = left + 120 + i * 220
        for x, value, color in [(cx - 28, obs, "#2b8cbe"), (cx + 22, exp, "#fdae61")]:
            h = 0 if value != value else plot_h * value / ymax
            parts.append(rect(x, top + plot_h - h, bar_w, h, color))
        parts.append(text(cx + 10, top + plot_h + 28, label, 12))
        if rat == rat:
            parts.append(text(cx + 10, top + plot_h - plot_h * max(obs, exp) / ymax - 8, f"{rat:.2f}x", 10))
    parts.append(text(35, top + plot_h / 2, "event fraction", 12, rotate=-90))
    parts.append(rect(610, 58, 14, 14, "#2b8cbe"))
    parts.append(text(630, 70, "observed", 11, "start"))
    parts.append(rect(700, 58, 14, 14, "#fdae61"))
    parts.append(text(720, 70, "circular null mean", 11, "start"))
    write_svg(exp_dir / "results" / "plots" / "observed_vs_null_breakpoint_relationships.svg", "\n".join(parts))


def plot_paired_by_length_svg(exp_dir: Path) -> None:
    rows = [
        row for row in read_tsv(exp_dir / "results" / "paired_arm_breakpoint_enrichment.tsv")
        if row["cna_type"] == "all" and row["metric"] == "same_ir_paired_arm_breakpoint" and row["length_stratum"] in LENGTH_ORDER
    ]
    if not rows:
        return
    by_null = defaultdict(dict)
    for row in rows:
        by_null[row["null_model"]][row["length_stratum"]] = ratio(row)
    vals = [by_null[n].get(l, math.nan) for n in ["circular_shift_null", "ir_pairing_null"] for l in LENGTH_ORDER]
    left, top, plot_w, plot_h = 85, 60, 720, 340
    ymax = finite_max(vals)
    y1 = top + plot_h - plot_h * min(1.0, ymax) / ymax
    parts = [text(450, 28, "Paired-arm breakpoint enrichment by CNA length", 16), line(left, top, left, top + plot_h), line(left, top + plot_h, left + plot_w, top + plot_h), line(left, y1, left + plot_w, y1, "#777")]
    bar_w = 24
    for i, length in enumerate(LENGTH_ORDER):
        cx = left + 75 + i * 140
        for j, null_model in enumerate(["circular_shift_null", "ir_pairing_null"]):
            value = by_null[null_model].get(length, math.nan)
            h = 0 if value != value else plot_h * value / ymax
            color = "#2b8cbe" if null_model == "circular_shift_null" else "#d95f0e"
            parts.append(rect(cx + (j - 0.5) * 32, top + plot_h - h, bar_w, h, color))
        parts.append(text(cx + 5, top + plot_h + 42, length, 10, rotate=25))
    parts.append(text(35, top + plot_h / 2, "observed / null mean", 12, rotate=-90))
    parts.append(rect(575, 58, 14, 14, "#2b8cbe"))
    parts.append(text(595, 70, "circular shift", 11, "start"))
    parts.append(rect(700, 58, 14, 14, "#d95f0e"))
    parts.append(text(720, 70, "IR pairing", 11, "start"))
    write_svg(exp_dir / "results" / "plots" / "paired_arm_enrichment_by_length.svg", "\n".join(parts))


def plot_homology_distribution_svg(exp_dir: Path, max_pairing_iterations: int = 0) -> None:
    hist = aggregate_homology_hist(exp_dir, max_pairing_iterations)
    if "observed" not in hist:
        return
    left, top, plot_w, plot_h = 85, 60, 720, 340
    series = []
    for model, color, label in [
        ("observed", "#2b8cbe", "observed"),
        ("circular_shift_null", "#fdae61", "circular null mean"),
        ("ir_pairing_null", "#d95f0e", "pairing null mean"),
    ]:
        vals = [hist.get(model, {}).get(i, 0.0) for i in range(100)]
        total = sum(vals)
        if total:
            series.append((label, color, [v / total for v in vals]))
    if not series:
        return
    ymax = finite_max([v for _, _, vals in series for v in vals])
    parts = [text(450, 28, "Homologous-offset distribution", 16), line(left, top, left, top + plot_h), line(left, top + plot_h, left + plot_w, top + plot_h)]
    for label, color, vals in series:
        pts = [(left + plot_w * (i + 0.5) / 100.0, top + plot_h - plot_h * vals[i] / ymax) for i in range(100)]
        parts.append(polyline(pts, color))
    parts.append(text(450, top + plot_h + 48, "homologous offset distance", 12))
    parts.append(text(35, top + plot_h / 2, "fraction of paired events", 12, rotate=-90))
    for i, (label, color, _vals) in enumerate(series):
        parts.append(rect(575, 58 + i * 20, 14, 14, color))
        parts.append(text(595, 70 + i * 20, label, 11, "start"))
    write_svg(exp_dir / "results" / "plots" / "homologous_offset_distribution.svg", "\n".join(parts))


def plot_boundary_distance_svg(exp_dir: Path) -> None:
    rows = [
        row for row in read_tsv(exp_dir / "results" / "ir_boundary_distance_enrichment.tsv")
        if row["cna_type"] == "all" and row["length_stratum"] == "all_lengths" and row["null_model"] == "circular_shift_null"
    ]
    if not rows:
        return
    collapsed = defaultdict(list)
    for row in rows:
        boundary_class = "inner" if row["boundary_type"] in {"left_inner", "right_inner"} else "outer"
        collapsed[(boundary_class, row["distance_bin"])].append(ratio(row))
    series = []
    for boundary_class, color in [("inner", "#2b8cbe"), ("outer", "#d95f0e")]:
        vals = []
        for dist in DIST_ORDER:
            xs = [v for v in collapsed[(boundary_class, dist)] if v == v]
            vals.append(sum(xs) / len(xs) if xs else math.nan)
        series.append((boundary_class, color, vals))
    left, top, plot_w, plot_h = 85, 60, 720, 340
    ymax = finite_max([v for _, _, vals in series for v in vals])
    y1 = top + plot_h - plot_h * min(1.0, ymax) / ymax
    parts = [text(450, 28, "Breakpoint enrichment by distance from IR boundaries", 16), line(left, top, left, top + plot_h), line(left, top + plot_h, left + plot_w, top + plot_h), line(left, y1, left + plot_w, y1, "#777")]
    for label, color, vals in series:
        pts = []
        for i, value in enumerate(vals):
            x = left + 70 + i * 145
            y = top + plot_h if value != value else top + plot_h - plot_h * value / ymax
            pts.append((x, y))
            parts.append(circle(x, y, color))
        parts.append(polyline(pts, color))
    for i, label in enumerate(DIST_ORDER):
        parts.append(text(left + 70 + i * 145, top + plot_h + 42, label, 10, rotate=25))
    parts.append(text(35, top + plot_h / 2, "observed / circular null mean", 12, rotate=-90))
    parts.append(rect(620, 58, 14, 14, "#2b8cbe"))
    parts.append(text(640, 70, "inner", 11, "start"))
    parts.append(rect(700, 58, 14, 14, "#d95f0e"))
    parts.append(text(720, 70, "outer", 11, "start"))
    write_svg(exp_dir / "results" / "plots" / "boundary_distance_enrichment.svg", "\n".join(parts))


def draw_chrom_series_svg(
    exp_dir: Path,
    filename: str,
    title: str,
    series: list[tuple[str, str, list[float]]],
    y_label: str = "observed / null mean",
) -> None:
    if not series:
        return
    values = [value for _label, _color, vals in series for value in vals]
    ymax = finite_max(values)
    left, top, plot_w, plot_h = 85, 60, 760, 340
    parts = [
        text(465, 28, title, 16),
        line(left, top, left, top + plot_h),
        line(left, top + plot_h, left + plot_w, top + plot_h),
    ]
    y1 = top + plot_h - plot_h * min(1.0, ymax) / ymax
    parts.append(line(left, y1, left + plot_w, y1, "#777"))
    x_step = plot_w / (len(CHROMS) - 1)
    for label, color, vals in series:
        pts = []
        for i, value in enumerate(vals):
            x = left + i * x_step
            y = top + plot_h if value != value else top + plot_h - plot_h * value / ymax
            pts.append((x, y))
            parts.append(circle(x, y, color))
        parts.append(polyline(pts, color))
    for i, chrom in enumerate(CHROMS):
        parts.append(text(left + i * x_step, top + plot_h + 24, chrom.replace("chr", ""), 9))
    parts.append(text(465, top + plot_h + 52, "chromosome", 12))
    parts.append(text(35, top + plot_h / 2, y_label, 12, rotate=-90))
    for i, (label, color, _vals) in enumerate(series):
        parts.append(rect(610, 58 + i * 20, 14, 14, color))
        parts.append(text(630, 70 + i * 20, label, 11, "start"))
    write_svg(exp_dir / "results" / "plots" / filename, "\n".join(parts), width=930, height=520)


def chrom_metric_values(path: Path, predicate) -> list[float]:
    by_chrom = {chrom: math.nan for chrom in CHROMS}
    for row in read_tsv(path):
        if predicate(row):
            by_chrom[row["chrom"]] = ratio(row)
    return [by_chrom[chrom] for chrom in CHROMS]


def plot_relationships_by_chrom_svg(exp_dir: Path) -> None:
    results = exp_dir / "results"
    specs = [
        (
            "any arm",
            "#2b8cbe",
            results / "breakpoint_arm_enrichment_by_chrom.tsv",
            lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "any_arm_breakpoint",
        ),
        (
            "single arm",
            "#d95f0e",
            results / "single_arm_breakpoint_enrichment_by_chrom.tsv",
            lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "single_arm_breakpoint_outside_same_ir",
        ),
        (
            "paired arms",
            "#31a354",
            results / "paired_arm_breakpoint_enrichment_by_chrom.tsv",
            lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "same_ir_paired_arm_breakpoint",
        ),
    ]
    series = [(label, color, chrom_metric_values(path, pred)) for label, color, path, pred in specs]
    draw_chrom_series_svg(exp_dir, "breakpoint_relationship_enrichment_by_chrom.svg", "Breakpoint relationship enrichment by chromosome", series)


def plot_paired_by_chrom_svg(exp_dir: Path) -> None:
    path = exp_dir / "results" / "paired_arm_breakpoint_enrichment_by_chrom.tsv"
    series = [
        (
            "circular shift",
            "#2b8cbe",
            chrom_metric_values(path, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "same_ir_paired_arm_breakpoint"),
        ),
        (
            "IR pairing",
            "#d95f0e",
            chrom_metric_values(path, lambda r: r["null_model"] == "ir_pairing_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "same_ir_paired_arm_breakpoint"),
        ),
    ]
    draw_chrom_series_svg(exp_dir, "paired_arm_enrichment_by_chrom.svg", "Paired-arm enrichment by chromosome", series)


def plot_homology_by_chrom_svg(exp_dir: Path) -> None:
    path = exp_dir / "results" / "homologous_offset_enrichment_by_chrom.tsv"
    series = [
        (
            "d <= 0.10 circular",
            "#2b8cbe",
            chrom_metric_values(path, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "fraction_d_le_0.10"),
        ),
        (
            "d <= 0.10 pairing",
            "#d95f0e",
            chrom_metric_values(path, lambda r: r["null_model"] == "ir_pairing_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "fraction_d_le_0.10"),
        ),
    ]
    draw_chrom_series_svg(exp_dir, "homologous_offset_d010_enrichment_by_chrom.svg", "Homologous-offset enrichment by chromosome", series)


def plot_boundary_by_chrom_svg(exp_dir: Path) -> None:
    path = exp_dir / "results" / "ir_boundary_distance_enrichment_by_chrom.tsv"
    rows = [
        row for row in read_tsv(path)
        if row["null_model"] == "circular_shift_null" and row["cna_type"] == "all" and row["length_stratum"] == "all_lengths" and row["distance_bin"] == "inside_arm"
    ]
    by_key = defaultdict(list)
    for row in rows:
        cls = "inner" if row["boundary_type"] in {"left_inner", "right_inner"} else "outer"
        by_key[(row["chrom"], cls)].append(ratio(row))
    series = []
    for label, color in [("inner inside-arm", "#2b8cbe"), ("outer inside-arm", "#d95f0e")]:
        cls = label.split()[0]
        vals = []
        for chrom in CHROMS:
            xs = [x for x in by_key[(chrom, cls)] if x == x]
            vals.append(sum(xs) / len(xs) if xs else math.nan)
        series.append((label, color, vals))
    draw_chrom_series_svg(exp_dir, "boundary_inside_arm_enrichment_by_chrom.svg", "IR boundary inside-arm enrichment by chromosome", series)


def write_all_svg_plots(exp_dir: Path, max_pairing_iterations: int = 0) -> None:
    plot_relationships_svg(exp_dir)
    plot_paired_by_length_svg(exp_dir)
    plot_homology_distribution_svg(exp_dir, max_pairing_iterations)
    plot_boundary_distance_svg(exp_dir)
    plot_relationships_by_chrom_svg(exp_dir)
    plot_paired_by_chrom_svg(exp_dir)
    plot_homology_by_chrom_svg(exp_dir)
    plot_boundary_by_chrom_svg(exp_dir)


def plot_relationships(exp_dir: Path, plt) -> None:
    rows = []
    for filename, metric, label in [
        ("breakpoint_arm_enrichment.tsv", "any_arm_breakpoint", "any arm"),
        ("single_arm_breakpoint_enrichment.tsv", "single_arm_breakpoint_outside_same_ir", "single arm"),
        ("paired_arm_breakpoint_enrichment.tsv", "same_ir_paired_arm_breakpoint", "paired arms"),
    ]:
        for row in read_tsv(exp_dir / "results" / filename):
            if row["null_model"] == "circular_shift_null" and row["cna_type"] == "all" and row["length_stratum"] == "all_lengths" and row["metric"] == metric:
                rows.append((label, fnum(row["observed_fraction"]), fnum(row["null_mean"]), ratio(row)))
    if not rows:
        return
    labels = [r[0] for r in rows]
    x = range(len(rows))
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.bar([i - 0.18 for i in x], [r[1] for r in rows], width=0.36, label="observed", color="#2b8cbe")
    ax.bar([i + 0.18 for i in x], [r[2] for r in rows], width=0.36, label="circular null mean", color="#fdae61")
    ax.set_xticks(list(x), labels)
    ax.set_ylabel("event fraction")
    ax.set_title("Breakpoint-IR relationship enrichment")
    ax.legend(frameon=False)
    for i, row in enumerate(rows):
        if row[3] == row[3]:
            ax.text(i, max(row[1], row[2]) * 1.03, f"{row[3]:.2f}x", ha="center", fontsize=8)
    savefig(fig, exp_dir / "results" / "plots" / "observed_vs_null_breakpoint_relationships.png")
    plt.close(fig)


def plot_paired_by_length(exp_dir: Path, plt) -> None:
    rows = [
        row for row in read_tsv(exp_dir / "results" / "paired_arm_breakpoint_enrichment.tsv")
        if row["cna_type"] == "all" and row["metric"] == "same_ir_paired_arm_breakpoint" and row["length_stratum"] in LENGTH_ORDER
    ]
    if not rows:
        return
    by_null = defaultdict(dict)
    for row in rows:
        by_null[row["null_model"]][row["length_stratum"]] = ratio(row)
    fig, ax = plt.subplots(figsize=(8, 4))
    x = list(range(len(LENGTH_ORDER)))
    colors = {"circular_shift_null": "#2b8cbe", "ir_pairing_null": "#d95f0e"}
    for j, null_model in enumerate(["circular_shift_null", "ir_pairing_null"]):
        vals = [by_null[null_model].get(length, math.nan) for length in LENGTH_ORDER]
        ax.bar([i + (j - 0.5) * 0.34 for i in x], vals, width=0.34, label=null_model.replace("_", " "), color=colors[null_model])
    ax.axhline(1.0, color="#555555", linewidth=1)
    ax.set_xticks(x, LENGTH_ORDER, rotation=25, ha="right")
    ax.set_ylabel("observed / null mean")
    ax.set_title("Paired-arm breakpoint enrichment by CNA length")
    ax.legend(frameon=False)
    savefig(fig, exp_dir / "results" / "plots" / "paired_arm_enrichment_by_length.png")
    plt.close(fig)


def aggregate_homology_hist(exp_dir: Path, max_pairing_iterations: int = 0):
    compact = exp_dir / "results" / "homologous_offset_distribution.tsv"
    if compact.exists():
        out = defaultdict(lambda: defaultdict(float))
        for row in read_tsv(compact):
            try:
                model = row["model"]
                bin_i = int(round(fnum(row["d_bin_start"]) * 100))
                out[model][bin_i] = fnum(row["fraction"])
            except Exception:
                continue
        return out
    counts = defaultdict(lambda: [0, 0])
    for chrom in CHROMS:
        for row in read_tsv(exp_dir / "results" / "by_chrom" / f"{chrom}.homologous_offset_hist.tsv"):
            if row["cna_type"] != "all" or row["length_stratum"] != "all_lengths":
                continue
            try:
                model = row["model"]
                iteration = int(row["iteration"])
                if model == "ir_pairing_null" and max_pairing_iterations > 0 and iteration > max_pairing_iterations:
                    continue
                key = (model, iteration, int(round(fnum(row["d_bin_start"]) * 100)))
                counts[key][0] += int(row["count"])
            except Exception:
                continue
    out = defaultdict(lambda: defaultdict(float))
    iter_seen = defaultdict(set)
    for (model, iteration, bin_i), value in counts.items():
        out[model][bin_i] += value[0]
        iter_seen[model].add(iteration)
    for model, iterations in iter_seen.items():
        if model == "observed":
            continue
        n = len(iterations)
        if n:
            for bin_i in out[model]:
                out[model][bin_i] /= n
    return out


def plot_homology_distribution(exp_dir: Path, plt, max_pairing_iterations: int = 0) -> None:
    hist = aggregate_homology_hist(exp_dir, max_pairing_iterations)
    if "observed" not in hist:
        return
    fig, ax = plt.subplots(figsize=(8, 4))
    x = [(i + 0.5) / 100.0 for i in range(100)]
    for model, color, label in [
        ("observed", "#2b8cbe", "observed"),
        ("circular_shift_null", "#fdae61", "circular null mean"),
        ("ir_pairing_null", "#d95f0e", "pairing null mean"),
    ]:
        vals = [hist.get(model, {}).get(i, 0.0) for i in range(100)]
        total = sum(vals)
        if not total:
            continue
        ax.plot(x, [v / total for v in vals], label=label, color=color, linewidth=1.8)
    ax.set_xlabel("homologous offset distance")
    ax.set_ylabel("fraction of paired events")
    ax.set_title("Homologous-offset distribution")
    ax.legend(frameon=False)
    savefig(fig, exp_dir / "results" / "plots" / "homologous_offset_distribution.png")
    plt.close(fig)


def plot_boundary_distance(exp_dir: Path, plt) -> None:
    rows = [
        row for row in read_tsv(exp_dir / "results" / "ir_boundary_distance_enrichment.tsv")
        if row["cna_type"] == "all" and row["length_stratum"] == "all_lengths" and row["null_model"] == "circular_shift_null"
    ]
    if not rows:
        return
    collapsed = defaultdict(list)
    for row in rows:
        boundary_class = "inner" if row["boundary_type"] in {"left_inner", "right_inner"} else "outer"
        collapsed[(boundary_class, row["distance_bin"])].append(ratio(row))
    fig, ax = plt.subplots(figsize=(8, 4))
    x = list(range(len(DIST_ORDER)))
    for j, boundary_class in enumerate(["inner", "outer"]):
        vals = []
        for dist in DIST_ORDER:
            xs = [v for v in collapsed[(boundary_class, dist)] if v == v]
            vals.append(sum(xs) / len(xs) if xs else math.nan)
        ax.plot(x, vals, marker="o", linewidth=1.8, label=f"{boundary_class} boundaries")
    ax.axhline(1.0, color="#555555", linewidth=1)
    ax.set_xticks(x, DIST_ORDER, rotation=25, ha="right")
    ax.set_ylabel("observed / circular null mean")
    ax.set_title("Breakpoint enrichment by distance from IR boundaries")
    ax.legend(frameon=False)
    savefig(fig, exp_dir / "results" / "plots" / "boundary_distance_enrichment.png")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--exp-dir", type=Path, required=True)
    parser.add_argument("--max-pairing-iterations", type=int, default=0)
    args = parser.parse_args()
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"[plot_breakpoint_ir] matplotlib unavailable, writing SVG plots instead: {exc}")
        write_all_svg_plots(args.exp_dir, args.max_pairing_iterations)
        print(f"wrote plots under {args.exp_dir / 'results' / 'plots'}")
        return 0
    plot_relationships(args.exp_dir, plt)
    plot_paired_by_length(args.exp_dir, plt)
    plot_homology_distribution(args.exp_dir, plt, args.max_pairing_iterations)
    plot_boundary_distance(args.exp_dir, plt)
    write_all_svg_plots(args.exp_dir, args.max_pairing_iterations)
    print(f"wrote plots under {args.exp_dir / 'results' / 'plots'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
