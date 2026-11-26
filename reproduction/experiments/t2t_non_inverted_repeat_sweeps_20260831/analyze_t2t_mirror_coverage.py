#!/usr/bin/env python3
"""Summarize T2T mirror-repeat arm union coverage and geometry."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def chrom_key(chrom: str) -> tuple[int, int]:
    if chrom.startswith("chr") and chrom[3:].isdigit():
        return (0, int(chrom[3:]))
    return (1, {"chrX": 23, "chrY": 24, "chrM": 25}.get(chrom, 99))


def read_chrom_sizes(path: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with path.open() as handle:
        for line in handle:
            if not line.strip():
                continue
            chrom, size, *_ = line.rstrip("\n").split("\t")
            sizes[chrom] = int(size)
    return sizes


def merge_interval_bp(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0
    intervals.sort()
    total = 0
    cur_s, cur_e = intervals[0]
    for start, end in intervals[1:]:
        if start <= cur_e:
            cur_e = max(cur_e, end)
        else:
            total += cur_e - cur_s
            cur_s, cur_e = start, end
    total += cur_e - cur_s
    return total


def maybe_float(value: str) -> float:
    try:
        return float(value)
    except Exception:
        return math.nan


def read_mirror_table(path: Path) -> tuple[list[tuple[int, int]], list[dict[str, object]]]:
    intervals: list[tuple[int, int]] = []
    points: list[dict[str, object]] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            left_start = int(float(row["left_start"]))
            left_end = int(float(row["left_end"]))
            right_start = int(float(row["right_start"]))
            right_end = int(float(row["right_end"]))
            intervals.append((left_start - 1, left_end))
            intervals.append((right_start - 1, right_end))
            points.append(
                {
                    "chrom": row.get("chrom", ""),
                    "left_start": left_start,
                    "left_end": left_end,
                    "right_start": right_start,
                    "right_end": right_end,
                    "arm_len_left": maybe_float(row.get("arm_len_left", "")),
                    "arm_len_right": maybe_float(row.get("arm_len_right", "")),
                    "mean_arm_len": maybe_float(row.get("mean_arm_len", "")),
                    "min_arm_len": maybe_float(row.get("min_arm_len", "")),
                    "spacer_len": maybe_float(row.get("spacer_len", "")),
                    "identity": maybe_float(row.get("identity", "")),
                }
            )
    return intervals, points


def quantile(values: list[float], q: float) -> float:
    vals = sorted(v for v in values if v == v)
    if not vals:
        return math.nan
    pos = q * (len(vals) - 1)
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return vals[lo]
    return vals[lo] * (hi - pos) + vals[hi] * (pos - lo)


def summarize_numeric(points: list[dict[str, object]], key: str) -> dict[str, float]:
    vals = [float(p[key]) for p in points if float(p[key]) == float(p[key])]
    if not vals:
        return {"min": math.nan, "median": math.nan, "max": math.nan}
    return {"min": min(vals), "median": quantile(vals, 0.5), "max": max(vals)}


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields: list[str] = []
    seen = set()
    for row in rows:
        for key in row:
            if key not in seen:
                fields.append(key)
                seen.add(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_dotplot_points(path: Path, points: list[dict[str, object]]) -> None:
    rows = []
    fields = [
        "chrom",
        "mean_arm_len",
        "min_arm_len",
        "arm_len_left",
        "arm_len_right",
        "spacer_len",
        "identity",
    ]
    for point in points:
        rows.append({key: point.get(key, "") for key in fields})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def plot_coverage(rows: list[dict[str, object]], total: dict[str, object], out_dir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir.mkdir(parents=True, exist_ok=True)
    rows = sorted(rows, key=lambda r: chrom_key(str(r["chrom"])))
    labels = [str(r["chrom"]).replace("chr", "") for r in rows]
    pct = [float(r["arm_union_pct_chrom"]) for r in rows]

    fig, ax = plt.subplots(figsize=(13.5, 5.8), facecolor="white")
    bars = ax.bar(range(len(rows)), pct, color="#4b7f9f", width=0.72)
    ax.set_title("T2T Mirror Repeat Arm-Union Coverage by Chromosome")
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("Arm-union coverage (% chromosome)")
    ax.set_xticks(range(len(rows)), labels)
    ax.grid(axis="y", color="#d9dee3", linewidth=0.8)
    ax.set_axisbelow(True)
    for bar, value in zip(bars, pct):
        if value >= 0.8:
            ax.text(bar.get_x() + bar.get_width() / 2, value, f"{value:.2f}", ha="center", va="bottom", fontsize=7)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"t2t_mirror_arm_union_coverage_by_chrom.{ext}", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.8, 4.8), facecolor="white")
    value = float(total["total_arm_union_pct_genome"])
    ax.bar(["T2T mirror"], [value], color="#4b7f9f", width=0.5)
    ax.set_title("T2T Mirror Repeat Arm-Union Coverage")
    ax.set_ylabel("Arm-union coverage (% included genome)")
    ax.set_ylim(0, max(0.1, value * 1.25))
    ax.grid(axis="y", color="#d9dee3", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.text(0, value, f"{value:.4f}%", ha="center", va="bottom", fontsize=11)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"t2t_mirror_arm_union_coverage_total.{ext}", dpi=220)
    plt.close(fig)


def plot_arm_vs_spacer(points: list[dict[str, object]], out_dir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir.mkdir(parents=True, exist_ok=True)
    xs = [float(p["spacer_len"]) + 1.0 for p in points if float(p["spacer_len"]) == float(p["spacer_len"]) and float(p["mean_arm_len"]) == float(p["mean_arm_len"])]
    ys = [float(p["mean_arm_len"]) for p in points if float(p["spacer_len"]) == float(p["spacer_len"]) and float(p["mean_arm_len"]) == float(p["mean_arm_len"])]
    cs = [float(p["identity"]) for p in points if float(p["spacer_len"]) == float(p["spacer_len"]) and float(p["mean_arm_len"]) == float(p["mean_arm_len"])]

    fig, ax = plt.subplots(figsize=(7.4, 5.8), facecolor="white")
    sc = ax.scatter(xs, ys, c=cs, s=7, cmap="viridis", alpha=0.45, linewidths=0, rasterized=True)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title("T2T Mirror Repeats: Arm Length vs Spacer")
    ax.set_xlabel("Spacer length + 1 (bp, log scale)")
    ax.set_ylabel("Mean arm length (bp, log scale)")
    ax.grid(color="#d9dee3", linewidth=0.7, which="both", alpha=0.65)
    cb = fig.colorbar(sc, ax=ax)
    cb.set_label("Identity (%)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"t2t_mirror_arm_length_vs_spacer_dotplot.{ext}", dpi=220)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirror-root", type=Path, required=True, help="Directory containing mirror/chr*/tables outputs, or the mirror directory itself.")
    parser.add_argument("--chrom-sizes", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--skip-plots", action="store_true")
    args = parser.parse_args()

    mirror_root = args.mirror_root
    if (mirror_root / "mirror").is_dir():
        mirror_root = mirror_root / "mirror"
    sizes = read_chrom_sizes(args.chrom_sizes)
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    coverage_rows: list[dict[str, object]] = []
    all_points: list[dict[str, object]] = []
    for chrom in CHROMS:
        table = mirror_root / chrom / "tables" / "all_arm1000_contained_filtered_compact.tsv"
        if not table.exists():
            raise FileNotFoundError(table)
        intervals, points = read_mirror_table(table)
        for point in points:
            point["chrom"] = chrom
        all_points.extend(points)
        arm_union_bp = merge_interval_bp(intervals)
        chrom_size = sizes[chrom]
        coverage_rows.append(
            {
                "assembly": "T2T-CHM13v2",
                "repeat_type": "mirror",
                "chrom": chrom,
                "chrom_size_bp": chrom_size,
                "retained_calls": len(points),
                "arm_union_bp": arm_union_bp,
                "arm_union_pct_chrom": f"{100.0 * arm_union_bp / chrom_size:.8f}",
            }
        )

    total_size = sum(int(r["chrom_size_bp"]) for r in coverage_rows)
    total_union = sum(int(r["arm_union_bp"]) for r in coverage_rows)
    total = {
        "assembly": "T2T-CHM13v2",
        "repeat_type": "mirror",
        "chromosomes_included": ",".join(CHROMS),
        "total_chrom_size_bp": total_size,
        "total_retained_calls": sum(int(r["retained_calls"]) for r in coverage_rows),
        "total_arm_union_bp": total_union,
        "total_arm_union_pct_genome": f"{100.0 * total_union / total_size:.8f}",
    }

    write_tsv(out_dir / "t2t_mirror_arm_union_coverage_by_chrom.tsv", coverage_rows)
    write_tsv(out_dir / "t2t_mirror_arm_union_coverage_total.tsv", [total])

    geometry_rows = []
    arm_summary = summarize_numeric(all_points, "mean_arm_len")
    spacer_summary = summarize_numeric(all_points, "spacer_len")
    identity_summary = summarize_numeric(all_points, "identity")
    geometry_rows.append(
        {
            "assembly": "T2T-CHM13v2",
            "repeat_type": "mirror",
            "retained_calls": len(all_points),
            "mean_arm_len_min": arm_summary["min"],
            "mean_arm_len_median": arm_summary["median"],
            "mean_arm_len_max": arm_summary["max"],
            "spacer_len_min": spacer_summary["min"],
            "spacer_len_median": spacer_summary["median"],
            "spacer_len_max": spacer_summary["max"],
            "identity_min": identity_summary["min"],
            "identity_median": identity_summary["median"],
            "identity_max": identity_summary["max"],
        }
    )
    write_tsv(out_dir / "t2t_mirror_geometry_summary.tsv", geometry_rows)
    write_dotplot_points(out_dir / "t2t_mirror_arm_length_vs_spacer_points.tsv", all_points)

    plot_dir = out_dir / "plots"
    if not args.skip_plots:
        plot_coverage(coverage_rows, total, plot_dir)
        plot_arm_vs_spacer(all_points, plot_dir)

    manifest = {
        "mirror_root": str(mirror_root),
        "chrom_sizes": str(args.chrom_sizes),
        "out_dir": str(out_dir),
        "chromosomes": CHROMS,
        "plots": sorted(str(p) for p in plot_dir.glob("*")),
        "tables": sorted(str(p) for p in out_dir.glob("*.tsv")),
    }
    (out_dir / "analysis_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"out_dir": str(out_dir), "retained_calls": len(all_points), "total_arm_union_bp": total_union, "total_arm_union_pct_genome": total["total_arm_union_pct_genome"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
