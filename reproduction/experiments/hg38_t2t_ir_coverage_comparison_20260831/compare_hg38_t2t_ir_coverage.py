#!/usr/bin/env python3
"""Compare hg38 and T2T full-genome inverted-repeat arm coverage."""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import tarfile
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def chrom_key(chrom: str) -> tuple[int, int]:
    if chrom.startswith("chr") and chrom[3:].isdigit():
        return (0, int(chrom[3:]))
    return (1, {"chrX": 23, "chrY": 24, "chrM": 25}.get(chrom, 99))


def merge_intervals(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0
    intervals.sort()
    total = 0
    cur_start, cur_end = intervals[0]
    for start, end in intervals[1:]:
        if start <= cur_end:
            if end > cur_end:
                cur_end = end
        else:
            total += cur_end - cur_start
            cur_start, cur_end = start, end
    total += cur_end - cur_start
    return total


def read_t2t_summary(path: Path) -> dict[str, dict[str, object]]:
    rows: dict[str, dict[str, object]] = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            chrom = row["chrom"]
            if chrom not in CHROMS:
                continue
            rows[chrom] = {
                "chrom": chrom,
                "assembly": "T2T-CHM13v2",
                "status": row["status"],
                "n_retained_calls": int(row["n_retained_calls"]),
                "chrom_size_bp": int(row["chrom_size_bp"]),
                "ir_arm_union_bp": int(row["ir_arm_union_bp_excluding_spacers"]),
            }
    return rows


def tar_text_member(tar: tarfile.TarFile, name: str) -> io.TextIOWrapper:
    member = tar.getmember(name)
    handle = tar.extractfile(member)
    if handle is None:
        raise FileNotFoundError(name)
    return io.TextIOWrapper(handle, encoding="utf-8", newline="")


def read_hg38_from_archive(path: Path) -> dict[str, dict[str, object]]:
    rows: dict[str, dict[str, object]] = {}
    with tarfile.open(path, "r:gz") as tar:
        for chrom in CHROMS:
            fai_name = f"chromosomes/{chrom}.hs1.fa.fai"
            table_name = f"dup_cache_only/{chrom}/tables/all_arm1000_contained_filtered_compact.tsv"
            with tar_text_member(tar, fai_name) as handle:
                first = handle.readline().rstrip("\n").split("\t")
                chrom_size = int(first[1])
            intervals: list[tuple[int, int]] = []
            n_calls = 0
            with tar_text_member(tar, table_name) as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                for row in reader:
                    n_calls += 1
                    left_start = int(row["left_start"])
                    left_end = int(row["left_end"])
                    right_start = int(row["right_start"])
                    right_end = int(row["right_end"])
                    intervals.append((left_start - 1, left_end))
                    intervals.append((right_start - 1, right_end))
            union_bp = merge_intervals(intervals)
            rows[chrom] = {
                "chrom": chrom,
                "assembly": "hg38",
                "status": "ok",
                "n_retained_calls": n_calls,
                "chrom_size_bp": chrom_size,
                "ir_arm_union_bp": union_bp,
            }
    return rows


def write_combined(rows: list[dict[str, object]], out_path: Path) -> None:
    fields = [
        "assembly",
        "chrom",
        "status",
        "n_retained_calls",
        "chrom_size_bp",
        "ir_arm_union_bp",
        "ir_arm_union_pct_chr",
    ]
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            out = dict(row)
            out["ir_arm_union_pct_chr"] = f"{100.0 * int(row['ir_arm_union_bp']) / int(row['chrom_size_bp']):.6f}"
            writer.writerow(out)


def write_totals(rows: list[dict[str, object]], out_path: Path) -> None:
    by_asm: dict[str, list[dict[str, object]]] = {}
    for row in rows:
        by_asm.setdefault(str(row["assembly"]), []).append(row)
    fields = [
        "assembly",
        "chromosomes_included",
        "total_retained_calls",
        "total_chrom_size_bp",
        "total_ir_arm_union_bp",
        "total_ir_arm_union_pct",
    ]
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for assembly in sorted(by_asm):
            asm_rows = by_asm[assembly]
            chrom_size = sum(int(row["chrom_size_bp"]) for row in asm_rows)
            union_bp = sum(int(row["ir_arm_union_bp"]) for row in asm_rows)
            writer.writerow(
                {
                    "assembly": assembly,
                    "chromosomes_included": ",".join(row["chrom"] for row in sorted(asm_rows, key=lambda r: chrom_key(str(r["chrom"])))),
                    "total_retained_calls": sum(int(row["n_retained_calls"]) for row in asm_rows),
                    "total_chrom_size_bp": chrom_size,
                    "total_ir_arm_union_bp": union_bp,
                    "total_ir_arm_union_pct": f"{100.0 * union_bp / chrom_size:.6f}",
                }
            )


def load_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def make_plots(combined_tsv: Path, totals_tsv: Path, out_dir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir.mkdir(parents=True, exist_ok=True)
    rows = [row for row in load_rows(combined_tsv) if row["chrom"] in CHROMS]
    totals = load_rows(totals_tsv)
    colors = {"hg38": "#4b7f9f", "T2T-CHM13v2": "#c87445"}

    chroms = CHROMS
    x = list(range(len(chroms)))
    width = 0.38
    fig, ax = plt.subplots(figsize=(14, 6), facecolor="white")
    for offset, assembly in [(-width / 2, "hg38"), (width / 2, "T2T-CHM13v2")]:
        lookup = {row["chrom"]: float(row["ir_arm_union_pct_chr"]) for row in rows if row["assembly"] == assembly}
        ax.bar([i + offset for i in x], [lookup.get(chrom, 0.0) for chrom in chroms], width=width, label=assembly, color=colors[assembly])
    ax.set_ylabel("IR arm union coverage (% chromosome)")
    ax.set_xlabel("Chromosome")
    ax.set_xticks(x)
    ax.set_xticklabels([chrom.replace("chr", "") for chrom in chroms])
    ax.grid(axis="y", color="#d9dee3", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, ncols=2)
    ax.set_title("Full-Genome Inverted Repeat Arm Coverage")
    fig.tight_layout()
    for suffix in ("png", "pdf"):
        fig.savefig(out_dir / f"hg38_vs_t2t_ir_arm_coverage_by_chrom.{suffix}", dpi=220)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6, 5), facecolor="white")
    assemblies = ["hg38", "T2T-CHM13v2"]
    total_lookup = {row["assembly"]: float(row["total_ir_arm_union_pct"]) for row in totals}
    ax.bar(assemblies, [total_lookup[assembly] for assembly in assemblies], color=[colors[assembly] for assembly in assemblies], width=0.55)
    ax.set_ylabel("IR arm union coverage (% total included bp)")
    ax.grid(axis="y", color="#d9dee3", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_title("Total Autosomes + chrX + chrY")
    for i, assembly in enumerate(assemblies):
        y = total_lookup[assembly]
        ax.text(i, y, f"{y:.2f}%", ha="center", va="bottom", fontsize=10)
    fig.tight_layout()
    for suffix in ("png", "pdf"):
        fig.savefig(out_dir / f"hg38_vs_t2t_ir_arm_coverage_total.{suffix}", dpi=220)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hg38-archive", type=Path, required=True)
    parser.add_argument("--t2t-summary", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    hg38 = read_hg38_from_archive(args.hg38_archive)
    t2t = read_t2t_summary(args.t2t_summary)
    rows: list[dict[str, object]] = []
    for assembly_rows in (hg38, t2t):
        rows.extend(assembly_rows[chrom] for chrom in sorted(assembly_rows, key=chrom_key))
    combined = args.out_dir / "hg38_t2t_ir_arm_coverage_by_chrom.tsv"
    totals = args.out_dir / "hg38_t2t_ir_arm_coverage_total.tsv"
    write_combined(rows, combined)
    write_totals(rows, totals)
    make_plots(combined, totals, args.out_dir / "plots")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
