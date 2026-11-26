#!/usr/bin/env python3
"""Render compact CNA breakpoint/IR enrichment plots as PNG and PDF.

This script intentionally uses only Pillow and reportlab from the bundled
workspace runtime, so it does not depend on matplotlib being installed.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen import canvas


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
LENGTH_ORDER = ["lt_100kb", "100kb_1Mb", "1Mb_10Mb", "10Mb_50Mb", "gt_50Mb"]
DIST_ORDER = ["inside_arm", "0_1kb", "1_10kb", "10_50kb", "50_100kb"]
COLORS = {
    "blue": (43, 140, 190),
    "orange": (217, 95, 14),
    "gold": (253, 174, 97),
    "green": (49, 163, 84),
    "purple": (117, 107, 177),
    "gray": (95, 95, 95),
    "light_gray": (226, 226, 226),
    "black": (30, 30, 30),
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fnum(value: object) -> float:
    try:
        return float(value)
    except Exception:
        return math.nan


def ratio(row: dict[str, str]) -> float:
    direct = fnum(row.get("observed_to_expected_ratio", "nan"))
    if direct == direct:
        return direct
    obs = fnum(row.get("observed_fraction", row.get("observed_value", "nan")))
    exp = fnum(row.get("null_mean", "nan"))
    return obs / exp if exp and exp == exp else math.nan


def load_font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    candidates = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    for path in candidates:
        try:
            return ImageFont.truetype(path, size)
        except Exception:
            pass
    return ImageFont.load_default()


TITLE = load_font(42, True)
AXIS = load_font(27)
TICK = load_font(23)
LEGEND = load_font(25)
SMALL = load_font(21)


def nice_ticks(ymax: float, n: int = 5) -> tuple[float, list[float]]:
    if not ymax or ymax != ymax:
        ymax = 1.0
    raw_top = ymax * 1.08
    exp = math.floor(math.log10(raw_top)) if raw_top > 0 else 0
    base = 10 ** exp
    for step in [1, 2, 2.5, 5, 10]:
        top = math.ceil(raw_top / (step * base)) * step * base
        ticks = [top * i / n for i in range(n + 1)]
        if len(ticks) >= 4:
            return top, ticks
    top = math.ceil(raw_top)
    return top, [top * i / n for i in range(n + 1)]


def fmt_tick(value: float, percent: bool = False) -> str:
    if percent:
        return f"{value:.0f}%" if value >= 1 else f"{value:.2g}%"
    if value >= 10:
        return f"{value:.0f}"
    if value >= 1:
        return f"{value:.1f}".rstrip("0").rstrip(".")
    return f"{value:.2g}"


class Chart:
    def __init__(self, title: str, y_label: str, ymax: float, percent: bool = False):
        self.w = 1800
        self.h = 1100
        self.left = 170
        self.right = 90
        self.top = 140
        self.bottom = 190
        self.x0 = self.left
        self.y0 = self.h - self.bottom
        self.x1 = self.w - self.right
        self.y1 = self.top
        self.plot_w = self.x1 - self.x0
        self.plot_h = self.y0 - self.y1
        self.ymax, self.ticks = nice_ticks(ymax)
        self.percent = percent
        self.img = Image.new("RGB", (self.w, self.h), "white")
        self.draw = ImageDraw.Draw(self.img)
        self.draw.text((self.w / 2, 42), title, fill=COLORS["black"], font=TITLE, anchor="mt")
        self.draw.text((self.left - 120, self.top - 55), y_label, fill=COLORS["black"], font=AXIS, anchor="la")
        self._axes()

    def sx_index(self, i: int, n: int) -> float:
        if n <= 1:
            return (self.x0 + self.x1) / 2
        return self.x0 + self.plot_w * i / (n - 1)

    def sx_frac(self, value: float) -> float:
        return self.x0 + self.plot_w * value

    def sy(self, value: float) -> float:
        if value != value:
            return self.y0
        return self.y0 - self.plot_h * value / self.ymax

    def _axes(self) -> None:
        for tick in self.ticks:
            y = self.sy(tick)
            self.draw.line((self.x0, y, self.x1, y), fill=COLORS["light_gray"], width=2)
            self.draw.text((self.x0 - 16, y), fmt_tick(tick, self.percent), fill=COLORS["black"], font=TICK, anchor="rm")
        self.draw.line((self.x0, self.y1, self.x0, self.y0), fill=COLORS["black"], width=3)
        self.draw.line((self.x0, self.y0, self.x1, self.y0), fill=COLORS["black"], width=3)

    def refline(self, value: float, label: str = "") -> None:
        if 0 <= value <= self.ymax:
            y = self.sy(value)
            self.draw.line((self.x0, y, self.x1, y), fill=(110, 110, 110), width=3)
            if label:
                self.draw.text((self.x1 + 8, y), label, fill=COLORS["gray"], font=SMALL, anchor="lm")

    def legend(self, items: list[tuple[str, tuple[int, int, int]]]) -> None:
        x = self.x1 - 430
        y = 70
        for label, color in items:
            self.draw.rectangle((x, y, x + 30, y + 22), fill=color)
            self.draw.text((x + 42, y + 11), label, fill=COLORS["black"], font=LEGEND, anchor="lm")
            y += 34

    def save(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        self.img.save(path)
        pdf = path.with_suffix(".pdf")
        c = canvas.Canvas(str(pdf), pagesize=(self.w, self.h))
        c.drawImage(ImageReader(self.img), 0, 0, width=self.w, height=self.h)
        c.showPage()
        c.save()


def values_max(series: list[list[float]], default: float = 1.0) -> float:
    vals = [v for xs in series for v in xs if v == v and v >= 0]
    return max(vals) if vals else default


def grouped_bar(path: Path, title: str, y_label: str, labels: list[str], series: list[tuple[str, tuple[int, int, int], list[float]]], percent: bool = False, ref_one: bool = False) -> None:
    chart = Chart(title, y_label, values_max([s[2] for s in series]), percent=percent)
    if ref_one:
        chart.refline(1.0, "1x")
    n = len(labels)
    group_w = chart.plot_w / max(1, n)
    bar_w = min(90, group_w / (len(series) + 1))
    for i, label in enumerate(labels):
        cx = chart.x0 + group_w * (i + 0.5)
        for j, (_name, color, vals) in enumerate(series):
            value = vals[i]
            x0 = cx + (j - (len(series) - 1) / 2) * bar_w * 1.25 - bar_w / 2
            y = chart.sy(value)
            chart.draw.rectangle((x0, y, x0 + bar_w, chart.y0), fill=color)
        chart.draw.text((cx, chart.y0 + 28), label, fill=COLORS["black"], font=TICK, anchor="mt")
    chart.legend([(name, color) for name, color, _vals in series])
    chart.save(path)


def line_plot(path: Path, title: str, y_label: str, labels: list[str], series: list[tuple[str, tuple[int, int, int], list[float]]], percent: bool = False, ref_one: bool = True) -> None:
    chart = Chart(title, y_label, values_max([s[2] for s in series]), percent=percent)
    if ref_one:
        chart.refline(1.0, "1x")
    n = len(labels)
    for name, color, vals in series:
        pts = []
        for i, value in enumerate(vals):
            x = chart.sx_index(i, n)
            y = chart.sy(value)
            pts.append((x, y))
            if value == value:
                chart.draw.ellipse((x - 7, y - 7, x + 7, y + 7), fill=color)
        if len(pts) > 1:
            chart.draw.line(pts, fill=color, width=5, joint="curve")
    for i, label in enumerate(labels):
        chart.draw.text((chart.sx_index(i, n), chart.y0 + 26), label, fill=COLORS["black"], font=SMALL, anchor="mt")
    chart.legend([(name, color) for name, color, _vals in series])
    chart.save(path)


def distribution_plot(path: Path, rows: list[dict[str, str]]) -> None:
    series = []
    for model, color, label in [
        ("observed", COLORS["blue"], "observed"),
        ("circular_shift_null", COLORS["gold"], "circular null"),
        ("ir_pairing_null", COLORS["orange"], "pairing null"),
    ]:
        vals = [0.0] * 100
        for row in rows:
            if row["model"] == model:
                idx = int(round(fnum(row["d_bin_start"]) * 100))
                if 0 <= idx < 100:
                    vals[idx] = fnum(row["fraction"]) * 100.0
        if any(v > 0 for v in vals):
            series.append((label, color, vals))
    chart = Chart("Homologous-offset distribution", "Paired events per bin", values_max([s[2] for s in series]), percent=True)
    for label, color, vals in series:
        pts = [(chart.sx_frac((i + 0.5) / 100.0), chart.sy(vals[i])) for i in range(100)]
        chart.draw.line(pts, fill=color, width=5)
    for xval in [0, 0.25, 0.5, 0.75, 1.0]:
        chart.draw.text((chart.sx_frac(xval), chart.y0 + 26), f"{xval:g}", fill=COLORS["black"], font=TICK, anchor="mt")
    chart.draw.text(((chart.x0 + chart.x1) / 2, chart.y0 + 78), "homologous offset distance", fill=COLORS["black"], font=AXIS, anchor="mt")
    chart.legend([(name, color) for name, color, _vals in series])
    chart.save(path)


def first_value(rows: list[dict[str, str]], predicate, field: str) -> float:
    for row in rows:
        if predicate(row):
            return fnum(row[field])
    return math.nan


def chrom_values(rows: list[dict[str, str]], predicate) -> list[float]:
    by_chrom = {chrom: math.nan for chrom in CHROMS}
    for row in rows:
        if predicate(row):
            by_chrom[row["chrom"]] = ratio(row)
    return [by_chrom[chrom] for chrom in CHROMS]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-dir", type=Path, required=True)
    args = parser.parse_args()
    results = args.results_dir
    plots = results / "plots"

    breakpoint = read_tsv(results / "breakpoint_arm_enrichment.tsv")
    single = read_tsv(results / "single_arm_breakpoint_enrichment.tsv")
    paired = read_tsv(results / "paired_arm_breakpoint_enrichment.tsv")
    homology = read_tsv(results / "homologous_offset_enrichment.tsv")
    boundary = read_tsv(results / "ir_boundary_distance_enrichment.tsv")
    dist = read_tsv(results / "homologous_offset_distribution.tsv")

    labels = ["any arm", "single arm", "paired arms"]
    obs = [
        first_value(breakpoint, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "any_arm_breakpoint", "observed_percent"),
        first_value(single, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths", "observed_percent"),
        first_value(paired, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths", "observed_percent"),
    ]
    null = [
        first_value(breakpoint, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "any_arm_breakpoint", "null_mean_percent"),
        first_value(single, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths", "null_mean_percent"),
        first_value(paired, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths", "null_mean_percent"),
    ]
    grouped_bar(
        plots / "observed_vs_null_breakpoint_relationships.png",
        "Breakpoint-IR relationship enrichment",
        "CNA events",
        labels,
        [("observed", COLORS["blue"], obs), ("circular null mean", COLORS["gold"], null)],
        percent=True,
    )

    grouped_bar(
        plots / "paired_arm_enrichment_by_length.png",
        "Paired-arm breakpoint enrichment by CNA length",
        "Observed / null mean",
        LENGTH_ORDER,
        [
            ("circular shift", COLORS["blue"], [ratio(r) for length in LENGTH_ORDER for r in paired if r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == length][: len(LENGTH_ORDER)]),
            ("IR pairing", COLORS["orange"], [ratio(r) for length in LENGTH_ORDER for r in paired if r["null_model"] == "ir_pairing_null" and r["cna_type"] == "all" and r["length_stratum"] == length][: len(LENGTH_ORDER)]),
        ],
        ref_one=True,
    )

    if dist:
        distribution_plot(plots / "homologous_offset_distribution.png", dist)

    boundary_series = []
    for cls, color in [("inner", COLORS["blue"]), ("outer", COLORS["orange"])]:
        vals = []
        for dbin in DIST_ORDER:
            xs = []
            for row in boundary:
                if row["null_model"] != "circular_shift_null" or row["cna_type"] != "all" or row["length_stratum"] != "all_lengths" or row["distance_bin"] != dbin:
                    continue
                is_inner = row["boundary_type"] in {"left_inner", "right_inner"}
                if (cls == "inner" and is_inner) or (cls == "outer" and not is_inner):
                    value = ratio(row)
                    if value == value:
                        xs.append(value)
            vals.append(sum(xs) / len(xs) if xs else math.nan)
        boundary_series.append((cls, color, vals))
    line_plot(plots / "boundary_distance_enrichment.png", "Breakpoint enrichment by distance from IR boundaries", "Observed / null mean", DIST_ORDER, boundary_series)

    breakpoint_chr = read_tsv(results / "breakpoint_arm_enrichment_by_chrom.tsv")
    single_chr = read_tsv(results / "single_arm_breakpoint_enrichment_by_chrom.tsv")
    paired_chr = read_tsv(results / "paired_arm_breakpoint_enrichment_by_chrom.tsv")
    hom_chr = read_tsv(results / "homologous_offset_enrichment_by_chrom.tsv")
    boundary_chr = read_tsv(results / "ir_boundary_distance_enrichment_by_chrom.tsv")
    xlabels = [c.replace("chr", "") for c in CHROMS]

    line_plot(
        plots / "breakpoint_relationship_enrichment_by_chrom.png",
        "Breakpoint relationship enrichment by chromosome",
        "Observed / null mean",
        xlabels,
        [
            ("any arm", COLORS["blue"], chrom_values(breakpoint_chr, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "any_arm_breakpoint")),
            ("single arm", COLORS["orange"], chrom_values(single_chr, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths")),
            ("paired arms", COLORS["green"], chrom_values(paired_chr, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths")),
        ],
    )

    line_plot(
        plots / "paired_arm_enrichment_by_chrom.png",
        "Paired-arm enrichment by chromosome",
        "Observed / null mean",
        xlabels,
        [
            ("circular shift", COLORS["blue"], chrom_values(paired_chr, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths")),
            ("IR pairing", COLORS["orange"], chrom_values(paired_chr, lambda r: r["null_model"] == "ir_pairing_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths")),
        ],
    )

    line_plot(
        plots / "homologous_offset_d010_enrichment_by_chrom.png",
        "Homologous-offset enrichment by chromosome",
        "Observed / null mean",
        xlabels,
        [
            ("d <= 0.10 circular", COLORS["blue"], chrom_values(hom_chr, lambda r: r["null_model"] == "circular_shift_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "fraction_d_le_0.10")),
            ("d <= 0.10 pairing", COLORS["orange"], chrom_values(hom_chr, lambda r: r["null_model"] == "ir_pairing_null" and r["cna_type"] == "all" and r["length_stratum"] == "all_lengths" and r["metric"] == "fraction_d_le_0.10")),
        ],
    )

    bseries = []
    for cls, color in [("inner", COLORS["blue"]), ("outer", COLORS["orange"])]:
        vals = []
        for chrom in CHROMS:
            xs = []
            for row in boundary_chr:
                if row["chrom"] != chrom or row["null_model"] != "circular_shift_null" or row["cna_type"] != "all" or row["length_stratum"] != "all_lengths" or row["distance_bin"] != "inside_arm":
                    continue
                is_inner = row["boundary_type"] in {"left_inner", "right_inner"}
                if (cls == "inner" and is_inner) or (cls == "outer" and not is_inner):
                    value = ratio(row)
                    if value == value:
                        xs.append(value)
            vals.append(sum(xs) / len(xs) if xs else math.nan)
        bseries.append((f"{cls} inside-arm", color, vals))
    line_plot(plots / "boundary_inside_arm_enrichment_by_chrom.png", "IR boundary inside-arm enrichment by chromosome", "Observed / null mean", xlabels, bseries)

    print(f"wrote PNG/PDF plots under {plots}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
