#!/usr/bin/env python3
"""Base-pair weighted DW-IRF arm enrichment analysis.

The core object is the merged union of IR arm intervals. Spacers are never
included in the coverage or enrichment calculations.
"""

from __future__ import annotations

import argparse
import gzip
import math
import os
import random
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

import matplotlib

os.environ.setdefault("MPLCONFIGDIR", str(Path.cwd() / ".matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(Path.cwd() / ".cache"))
matplotlib.use("Agg")
import matplotlib.pyplot as plt


Interval = Tuple[int, int]
IntervalMap = Dict[str, List[Interval]]


CHROM_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
DWIRF_DEFAULT_TABLE = "all_arm1000_contained_filtered_compact.tsv"


def log(message: str) -> None:
    print(f"[ir_arm_enrichment] {message}", file=sys.stderr, flush=True)


def natural_chrom_key(chrom: str) -> Tuple[int, str]:
    if chrom in CHROM_ORDER:
        return (CHROM_ORDER.index(chrom), chrom)
    return (len(CHROM_ORDER), chrom)


def read_genome_sizes(path: Path, chroms: Optional[set[str]] = None) -> Dict[str, int]:
    sizes: Dict[str, int] = {}
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            chrom, size = fields[0], int(fields[1])
            if chroms is None or chrom in chroms:
                sizes[chrom] = size
    if not sizes:
        raise ValueError(f"No genome sizes loaded from {path}")
    return dict(sorted(sizes.items(), key=lambda kv: natural_chrom_key(kv[0])))


def interval_bp(intervals: Sequence[Interval]) -> int:
    return int(sum(end - start for start, end in intervals))


def merge_intervals(intervals: Iterable[Interval], chrom_size: Optional[int] = None) -> List[Interval]:
    clean: List[Interval] = []
    for start, end in intervals:
        if chrom_size is not None:
            start = max(0, min(start, chrom_size))
            end = max(0, min(end, chrom_size))
        if end > start:
            clean.append((int(start), int(end)))
    if not clean:
        return []
    clean.sort()
    merged: List[Interval] = []
    cur_start, cur_end = clean[0]
    for start, end in clean[1:]:
        if start <= cur_end:
            if end > cur_end:
                cur_end = end
        else:
            merged.append((cur_start, cur_end))
            cur_start, cur_end = start, end
    merged.append((cur_start, cur_end))
    return merged


def intersect_intervals(a: Sequence[Interval], b: Sequence[Interval]) -> List[Interval]:
    i = 0
    j = 0
    out: List[Interval] = []
    while i < len(a) and j < len(b):
        a_start, a_end = a[i]
        b_start, b_end = b[j]
        start = max(a_start, b_start)
        end = min(a_end, b_end)
        if end > start:
            out.append((start, end))
        if a_end <= b_end:
            i += 1
        else:
            j += 1
    return merge_intervals(out)


def intersect_bp(a: Sequence[Interval], b: Sequence[Interval]) -> int:
    i = 0
    j = 0
    bp = 0
    while i < len(a) and j < len(b):
        a_start, a_end = a[i]
        b_start, b_end = b[j]
        start = max(a_start, b_start)
        end = min(a_end, b_end)
        if end > start:
            bp += end - start
        if a_end <= b_end:
            i += 1
        else:
            j += 1
    return int(bp)


def subtract_intervals(base: Sequence[Interval], subtract: Sequence[Interval]) -> List[Interval]:
    if not base:
        return []
    if not subtract:
        return list(base)
    out: List[Interval] = []
    j = 0
    for start, end in base:
        cur = start
        while j < len(subtract) and subtract[j][1] <= start:
            j += 1
        k = j
        while k < len(subtract) and subtract[k][0] < end:
            sub_start, sub_end = subtract[k]
            if sub_start > cur:
                out.append((cur, min(sub_start, end)))
            cur = max(cur, sub_end)
            if cur >= end:
                break
            k += 1
        if cur < end:
            out.append((cur, end))
    return out


def build_whole_genome_intervals(genome_sizes: Dict[str, int]) -> IntervalMap:
    return {chrom: [(0, size)] for chrom, size in genome_sizes.items()}


def load_bed(path: Path, genome_sizes: Dict[str, int], chroms: Optional[set[str]] = None) -> IntervalMap:
    opener = gzip.open if path.suffix == ".gz" else open
    by_chrom: Dict[str, List[Interval]] = defaultdict(list)
    with opener(path, "rt") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            chrom = fields[0]
            if chroms is not None and chrom not in chroms:
                continue
            if chrom not in genome_sizes:
                continue
            start = int(float(fields[1]))
            end = int(float(fields[2]))
            if end > start:
                by_chrom[chrom].append((start, end))
    return {
        chrom: merge_intervals(by_chrom.get(chrom, []), size)
        for chrom, size in genome_sizes.items()
    }


def write_bed(intervals: IntervalMap, path: Path, name: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as out:
        for chrom in sorted(intervals, key=natural_chrom_key):
            for start, end in intervals[chrom]:
                out.write(f"{chrom}\t{start}\t{end}\t{name}\n")


def discover_ir_tsvs(ir_input: Path, chroms: Optional[set[str]] = None) -> List[Path]:
    if ir_input.is_file():
        return [ir_input]
    if not ir_input.is_dir():
        raise FileNotFoundError(f"IR input does not exist: {ir_input}")
    direct = sorted(ir_input.glob("*.tsv"))
    if direct:
        return direct
    found = sorted(ir_input.glob(f"*/tables/{DWIRF_DEFAULT_TABLE}"))
    if chroms is not None:
        found = [path for path in found if path.parent.parent.name in chroms]
    if not found:
        raise FileNotFoundError(
            f"No TSVs found under {ir_input}; expected a TSV file or */tables/{DWIRF_DEFAULT_TABLE}"
        )
    return found


def load_and_merge_ir_arms(
    ir_input: Path,
    genome_sizes: Dict[str, int],
    chroms: Optional[set[str]],
    min_arm: Optional[float],
    min_identity: Optional[float],
    chunksize: int,
) -> Tuple[IntervalMap, Dict[str, int]]:
    required = ["chrom", "left_start", "left_end", "right_start", "right_end"]
    optional = ["min_arm_len", "mean_arm_len", "identity"]
    paths = discover_ir_tsvs(ir_input, chroms)
    log(f"Reading {len(paths)} DW-IRF TSV file(s)")

    arms_by_chrom: Dict[str, List[np.ndarray]] = defaultdict(list)
    stats = {
        "total_input_ir_rows_read": 0,
        "original_ir_calls": 0,
        "filtered_ir_calls": 0,
        "raw_arm_intervals": 0,
        "raw_arm_bp": 0,
    }

    for path in paths:
        header = pd.read_csv(path, sep="\t", nrows=0)
        missing = [col for col in required if col not in header.columns]
        if missing:
            raise ValueError(f"{path} is missing required DW-IRF columns: {missing}")
        usecols = [col for col in required + optional if col in header.columns]
        for chunk in pd.read_csv(path, sep="\t", usecols=usecols, chunksize=chunksize):
            stats["total_input_ir_rows_read"] += len(chunk)
            if chroms is not None:
                chunk = chunk[chunk["chrom"].isin(chroms)]
            chunk = chunk[chunk["chrom"].isin(genome_sizes.keys())]
            stats["original_ir_calls"] += len(chunk)
            if min_arm is not None:
                arm_col = "min_arm_len" if "min_arm_len" in chunk.columns else "mean_arm_len"
                if arm_col not in chunk.columns:
                    raise ValueError("--min-arm requested, but no min_arm_len or mean_arm_len column exists")
                chunk = chunk[pd.to_numeric(chunk[arm_col], errors="coerce") >= min_arm]
            if min_identity is not None:
                if "identity" not in chunk.columns:
                    raise ValueError("--min-identity requested, but no identity column exists")
                chunk = chunk[pd.to_numeric(chunk["identity"], errors="coerce") >= min_identity]
            if chunk.empty:
                continue
            stats["filtered_ir_calls"] += len(chunk)

            for side in ("left", "right"):
                starts_1based = pd.to_numeric(chunk[f"{side}_start"], errors="coerce").to_numpy()
                ends_inclusive = pd.to_numeric(chunk[f"{side}_end"], errors="coerce").to_numpy()
                valid = np.isfinite(starts_1based) & np.isfinite(ends_inclusive)
                if not np.any(valid):
                    continue
                sub = chunk.loc[valid, ["chrom"]].reset_index(drop=True)
                starts_1based = starts_1based[valid].astype(np.int64)
                ends_inclusive = ends_inclusive[valid].astype(np.int64)

                # DW-IRF compact output stores arm coordinates as 1-based inclusive:
                # arm length = end - start + 1. BED uses 0-based half-open
                # intervals, so start becomes start - 1 and end stays unchanged.
                starts_bed = starts_1based - 1
                ends_bed = ends_inclusive
                valid_len = ends_bed > starts_bed
                if not np.any(valid_len):
                    continue
                sub = sub.loc[valid_len].reset_index(drop=True)
                starts_bed = starts_bed[valid_len]
                ends_bed = ends_bed[valid_len]

                for chrom, group_idx in sub.groupby("chrom", sort=False).groups.items():
                    idx = np.fromiter(group_idx, dtype=np.int64)
                    size = genome_sizes[str(chrom)]
                    s = np.clip(starts_bed[idx], 0, size)
                    e = np.clip(ends_bed[idx], 0, size)
                    ok = e > s
                    if not np.any(ok):
                        continue
                    arr = np.column_stack([s[ok], e[ok]]).astype(np.int64, copy=False)
                    arms_by_chrom[str(chrom)].append(arr)
                    stats["raw_arm_intervals"] += int(arr.shape[0])
                    stats["raw_arm_bp"] += int(np.sum(arr[:, 1] - arr[:, 0]))

    merged: IntervalMap = {}
    for chrom, size in genome_sizes.items():
        chunks = arms_by_chrom.get(chrom, [])
        if not chunks:
            merged[chrom] = []
            continue
        arr = np.concatenate(chunks, axis=0)
        order = np.lexsort((arr[:, 1], arr[:, 0]))
        arr = arr[order]
        chrom_merged: List[Interval] = []
        cur_start = int(arr[0, 0])
        cur_end = int(arr[0, 1])
        for start_i, end_i in arr[1:]:
            start = int(start_i)
            end = int(end_i)
            if start <= cur_end:
                if end > cur_end:
                    cur_end = end
            else:
                chrom_merged.append((cur_start, cur_end))
                cur_start, cur_end = start, end
        chrom_merged.append((cur_start, cur_end))
        merged[chrom] = chrom_merged
        log(f"Merged {chrom}: {arr.shape[0]} raw arms -> {len(chrom_merged)} arm-union intervals")

    stats["merged_arm_intervals"] = sum(len(v) for v in merged.values())
    stats["merged_arm_bp"] = sum(interval_bp(v) for v in merged.values())
    stats["bp_collapsed_by_merging"] = stats["raw_arm_bp"] - stats["merged_arm_bp"]
    return merged, stats


def parse_gff_attributes(attr_text: str) -> Dict[str, str]:
    attrs: Dict[str, str] = {}
    for part in attr_text.split(";"):
        if "=" in part:
            key, value = part.split("=", 1)
            attrs[key] = value
    return attrs


def gff_to_chrom_map(gff_path: Path) -> Dict[str, str]:
    opener = gzip.open if gff_path.suffix == ".gz" else open
    mapping: Dict[str, str] = {}
    with opener(gff_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            if fields[2] != "region":
                continue
            attrs = parse_gff_attributes(fields[8])
            if attrs.get("gbkey") != "Src" or attrs.get("genome") != "chromosome":
                continue
            seqid = fields[0]
            chrom_raw = attrs.get("chromosome") or attrs.get("Name") or seqid
            chrom = chrom_raw if chrom_raw.startswith("chr") else f"chr{chrom_raw}"
            mapping[seqid] = chrom
    return mapping


def derive_refseq_annotations_from_gff(
    gff_path: Path,
    genome_sizes: Dict[str, int],
    valid: IntervalMap,
    include_intergenic: bool,
) -> Dict[str, IntervalMap]:
    opener = gzip.open if gff_path.suffix == ".gz" else open
    seqid_to_chrom = gff_to_chrom_map(gff_path)
    genes: Dict[str, List[Interval]] = defaultdict(list)
    exons: Dict[str, List[Interval]] = defaultdict(list)
    with opener(gff_path, "rt") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            seqid, _, feature, start_text, end_text = fields[:5]
            chrom = seqid_to_chrom.get(seqid)
            if chrom not in genome_sizes:
                continue
            if feature not in {"gene", "exon"}:
                continue
            start = int(start_text) - 1
            end = int(end_text)
            if end <= start:
                continue
            if feature == "gene":
                genes[chrom].append((start, end))
            else:
                exons[chrom].append((start, end))

    gene_map: IntervalMap = {}
    exon_map: IntervalMap = {}
    intron_map: IntervalMap = {}
    intergenic_map: IntervalMap = {}
    for chrom, size in genome_sizes.items():
        gene_map[chrom] = intersect_intervals(merge_intervals(genes.get(chrom, []), size), valid[chrom])
        exon_map[chrom] = intersect_intervals(merge_intervals(exons.get(chrom, []), size), valid[chrom])
        intron_map[chrom] = subtract_intervals(gene_map[chrom], exon_map[chrom])
        if include_intergenic:
            intergenic_map[chrom] = subtract_intervals(valid[chrom], gene_map[chrom])

    annotations = {
        "gene_body": gene_map,
        "exon": exon_map,
        "intron": intron_map,
    }
    if include_intergenic:
        annotations["intergenic"] = intergenic_map
    return annotations


def parse_annotation_args(
    annotation_args: Sequence[Sequence[str]],
    genome_sizes: Dict[str, int],
    chroms: Optional[set[str]],
) -> Dict[str, IntervalMap]:
    annotations: Dict[str, IntervalMap] = {}
    for item in annotation_args:
        if len(item) != 2:
            raise ValueError("--annotation requires NAME PATH")
        name, path_text = item
        path = Path(path_text)
        if not path.exists():
            raise FileNotFoundError(f"Annotation BED not found: {path}")
        annotations[name] = load_bed(path, genome_sizes, chroms)
    return annotations


def apply_valid(intervals: IntervalMap, valid: IntervalMap, genome_sizes: Dict[str, int]) -> IntervalMap:
    return {chrom: intersect_intervals(intervals.get(chrom, []), valid[chrom]) for chrom in genome_sizes}


def total_bp(intervals: IntervalMap) -> int:
    return sum(interval_bp(v) for v in intervals.values())


def binned_coverage(
    ir_valid: IntervalMap,
    valid: IntervalMap,
    genome_sizes: Dict[str, int],
    bin_size: int,
) -> pd.DataFrame:
    rows = []
    for chrom, size in genome_sizes.items():
        for start in range(0, size, bin_size):
            end = min(start + bin_size, size)
            bin_interval = [(start, end)]
            valid_bp = intersect_bp(bin_interval, valid[chrom])
            ir_bp = intersect_bp(bin_interval, ir_valid[chrom])
            rows.append(
                {
                    "chrom": chrom,
                    "bin_start": start,
                    "bin_end": end,
                    "valid_bp_in_bin": valid_bp,
                    "ir_arm_bp_in_bin": ir_bp,
                    "ir_arm_fraction": ir_bp / valid_bp if valid_bp else np.nan,
                }
            )
    return pd.DataFrame(rows)


def chromosome_summary(ir_valid: IntervalMap, valid: IntervalMap, genome_sizes: Dict[str, int]) -> pd.DataFrame:
    rows = []
    for chrom in genome_sizes:
        valid_bp = interval_bp(valid[chrom])
        ir_bp = interval_bp(ir_valid[chrom])
        rows.append(
            {
                "chrom": chrom,
                "valid_bp": valid_bp,
                "ir_arm_bp": ir_bp,
                "ir_arm_fraction": ir_bp / valid_bp if valid_bp else np.nan,
            }
        )
    return pd.DataFrame(rows)


def enrichment_rows(
    ir_valid: IntervalMap,
    annotations: Dict[str, IntervalMap],
    valid: IntervalMap,
    genome_sizes: Dict[str, int],
) -> pd.DataFrame:
    valid_genome_bp = total_bp(valid)
    ir_arm_bp_total = total_bp(ir_valid)
    rows = []
    for annotation, intervals in annotations.items():
        ann_valid = apply_valid(intervals, valid, genome_sizes)
        annotation_bp = total_bp(ann_valid)
        ir_bp_in_ann = sum(intersect_bp(ir_valid[chrom], ann_valid[chrom]) for chrom in genome_sizes)
        observed = ir_bp_in_ann / ir_arm_bp_total if ir_arm_bp_total else np.nan
        expected = annotation_bp / valid_genome_bp if valid_genome_bp else np.nan
        fold = observed / expected if expected and not np.isnan(observed) else np.nan
        rows.append(
            {
                "annotation": annotation,
                "annotation_bp": annotation_bp,
                "valid_genome_bp": valid_genome_bp,
                "ir_arm_bp_total": ir_arm_bp_total,
                "ir_arm_bp_in_annotation": ir_bp_in_ann,
                "observed_fraction": observed,
                "expected_fraction": expected,
                "fold_enrichment": fold,
                "log2_enrichment": math.log2(fold) if fold and fold > 0 else np.nan,
            }
        )
    return pd.DataFrame(rows)


def circular_shift_one_chrom(intervals: Sequence[Interval], chrom_size: int, shift: int) -> List[Interval]:
    if chrom_size <= 0 or not intervals:
        return []
    shifted: List[Interval] = []
    for start, end in intervals:
        length = end - start
        if length >= chrom_size:
            shifted.append((0, chrom_size))
            continue
        new_start = (start + shift) % chrom_size
        new_end = new_start + length
        if new_end <= chrom_size:
            shifted.append((new_start, new_end))
        else:
            shifted.append((new_start, chrom_size))
            shifted.append((0, new_end - chrom_size))
    return merge_intervals(shifted, chrom_size)


def run_permutations(
    ir_merged: IntervalMap,
    annotations: Dict[str, IntervalMap],
    valid: IntervalMap,
    genome_sizes: Dict[str, int],
    observed: pd.DataFrame,
    n_permutations: int,
    seed: int,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    if n_permutations <= 0:
        return pd.DataFrame(), observed.copy()

    rng = random.Random(seed)
    null_values: Dict[str, List[float]] = {ann: [] for ann in annotations}
    per_perm_rows = []
    log(
        "Circular shifts use chromosome coordinates and are intersected with the valid genome afterward"
    )
    for perm_i in range(1, n_permutations + 1):
        shifted: IntervalMap = {}
        for chrom, size in genome_sizes.items():
            shift = rng.randrange(size) if size > 0 else 0
            shifted[chrom] = circular_shift_one_chrom(ir_merged.get(chrom, []), size, shift)
        shifted_valid = apply_valid(shifted, valid, genome_sizes)
        enr = enrichment_rows(shifted_valid, annotations, valid, genome_sizes)
        for row in enr.itertuples(index=False):
            value = float(row.log2_enrichment) if not pd.isna(row.log2_enrichment) else np.nan
            null_values[row.annotation].append(value)
            per_perm_rows.append(
                {
                    "permutation": perm_i,
                    "annotation": row.annotation,
                    "log2_enrichment": value,
                    "fold_enrichment": row.fold_enrichment,
                    "ir_arm_bp_in_annotation": row.ir_arm_bp_in_annotation,
                    "ir_arm_bp_total": row.ir_arm_bp_total,
                }
            )
        if perm_i == 1 or perm_i % 100 == 0 or perm_i == n_permutations:
            log(f"Completed permutation {perm_i}/{n_permutations}")

    summary_rows = []
    observed_by_ann = observed.set_index("annotation")["log2_enrichment"].to_dict()
    for annotation, values in null_values.items():
        arr = np.array(values, dtype=float)
        arr = arr[np.isfinite(arr)]
        obs = observed_by_ann.get(annotation, np.nan)
        if arr.size == 0 or pd.isna(obs):
            summary_rows.append({"annotation": annotation, "observed_log2_enrichment": obs})
            continue
        median = float(np.median(arr))
        summary_rows.append(
            {
                "annotation": annotation,
                "observed_log2_enrichment": obs,
                "null_mean_log2_enrichment": float(np.mean(arr)),
                "null_median_log2_enrichment": median,
                "null_p025_log2_enrichment": float(np.quantile(arr, 0.025)),
                "null_p975_log2_enrichment": float(np.quantile(arr, 0.975)),
                "empirical_p_two_sided": (1 + int(np.sum(np.abs(arr - median) >= abs(obs - median))))
                / (arr.size + 1),
                "empirical_p_enriched": (1 + int(np.sum(arr >= obs))) / (arr.size + 1),
                "empirical_p_depleted": (1 + int(np.sum(arr <= obs))) / (arr.size + 1),
            }
        )
    return pd.DataFrame(per_perm_rows), pd.DataFrame(summary_rows)


def pretty_label(annotation: str) -> str:
    labels = {
        "gene_body": "Gene body",
        "exon": "Exon",
        "intron": "Intron",
        "intergenic": "Intergenic",
        "repeatmasker": "RepeatMasker",
        "repeat": "RepeatMasker",
        "segdup": "Segmental duplication",
        "segmental_duplication": "Segmental duplication",
        "censat": "CenSat",
    }
    return labels.get(annotation, annotation.replace("_", " ").title())


def plot_enrichment(enrichment: pd.DataFrame, perm_summary: pd.DataFrame, out_prefix: Path) -> None:
    plot_df = enrichment.copy()
    if not perm_summary.empty:
        plot_df = plot_df.merge(perm_summary, on="annotation", how="left")
    plot_df = plot_df[np.isfinite(plot_df["log2_enrichment"])].copy()
    plot_df = plot_df.sort_values("log2_enrichment")
    if plot_df.empty:
        log("Skipping enrichment plot because no finite enrichment values exist")
        return
    y = np.arange(len(plot_df))
    colors = ["#6C8EBF" if x >= 0 else "#8FA097" for x in plot_df["log2_enrichment"]]
    fig_h = max(2.4, 0.42 * len(plot_df) + 1.0)
    fig, ax = plt.subplots(figsize=(5.2, fig_h), dpi=300)
    ax.axvline(0, color="#9AA3B2", linewidth=0.9)
    ax.barh(y, plot_df["log2_enrichment"], color=colors, edgecolor="#647089", linewidth=0.7)
    if {"null_p025_log2_enrichment", "null_p975_log2_enrichment"}.issubset(plot_df.columns):
        finite_ci = np.isfinite(plot_df["null_p025_log2_enrichment"]) & np.isfinite(
            plot_df["null_p975_log2_enrichment"]
        )
        if finite_ci.any():
            ax.hlines(
                y[finite_ci.to_numpy()],
                plot_df.loc[finite_ci, "null_p025_log2_enrichment"],
                plot_df.loc[finite_ci, "null_p975_log2_enrichment"],
                color="#1F2937",
                linewidth=1.0,
            )
    ax.set_yticks(y)
    ax.set_yticklabels([pretty_label(a) for a in plot_df["annotation"]], fontname="Arial")
    ax.set_xlabel("log2 enrichment of IR-arm coverage", fontname="Arial")
    ax.set_title("Long IR arms are enriched in specific genomic contexts", fontname="Arial", loc="center")
    ax.grid(axis="x", color="#E2E8F0", linewidth=0.6)
    ax.set_axisbelow(True)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#9AA3B2")
    ax.spines["bottom"].set_color("#9AA3B2")
    fig.tight_layout()
    fig.savefig(out_prefix.with_suffix(".annotation_enrichment.log2_fold.png"), dpi=600)
    fig.savefig(out_prefix.with_suffix(".annotation_enrichment.log2_fold.pdf"))
    plt.close(fig)


def plot_binned_coverage(bins: pd.DataFrame, genome_sizes: Dict[str, int], out_prefix: Path) -> None:
    plot_df = bins.copy()
    chrom_offsets: Dict[str, int] = {}
    offset = 0
    centers = []
    labels = []
    for chrom, size in genome_sizes.items():
        chrom_offsets[chrom] = offset
        centers.append(offset + size / 2)
        labels.append(chrom.replace("chr", ""))
        offset += size
    plot_df["x"] = plot_df.apply(
        lambda row: chrom_offsets[row["chrom"]] + (row["bin_start"] + row["bin_end"]) / 2, axis=1
    )
    fig, ax = plt.subplots(figsize=(6.2, 2.6), dpi=300)
    ax.plot(plot_df["x"], plot_df["ir_arm_fraction"] * 100.0, color="#6C8EBF", linewidth=0.8)
    for chrom, off in chrom_offsets.items():
        ax.axvline(off, color="#E2E8F0", linewidth=0.45, zorder=0)
    ax.set_xticks(centers)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontname="Arial", fontsize=7)
    ax.set_ylabel("IR-arm coverage (%)", fontname="Arial")
    ax.set_xlabel("Chromosome", fontname="Arial")
    ax.set_title("Genome-wide merged IR-arm coverage", fontname="Arial", loc="center")
    ax.grid(axis="y", color="#E2E8F0", linewidth=0.6)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_color("#9AA3B2")
    ax.spines["bottom"].set_color("#9AA3B2")
    fig.tight_layout()
    fig.savefig(out_prefix.with_suffix(".binned_ir_arm_coverage.png"), dpi=600)
    fig.savefig(out_prefix.with_suffix(".binned_ir_arm_coverage.pdf"))
    plt.close(fig)


def write_stats(stats: Dict[str, int], out_prefix: Path) -> None:
    path = out_prefix.with_suffix(".ir_arm_union_stats.tsv")
    with path.open("w") as out:
        out.write("metric\tvalue\n")
        for key in [
            "total_input_ir_rows_read",
            "original_ir_calls",
            "filtered_ir_calls",
            "raw_arm_intervals",
            "raw_arm_bp",
            "merged_arm_intervals",
            "merged_arm_bp",
            "bp_collapsed_by_merging",
        ]:
            out.write(f"{key}\t{stats.get(key, 0)}\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ir-tsv", required=True, type=Path, help="DW-IRF TSV file or sweep data directory")
    parser.add_argument("--genome-sizes", required=True, type=Path, help="Two-column chrom sizes file")
    parser.add_argument("--annotation", nargs=2, action="append", default=[], metavar=("NAME", "BED"))
    parser.add_argument("--gff", type=Path, help="GFF3 file used to derive gene_body/exon/intron annotations")
    parser.add_argument("--include-intergenic", action="store_true", help="Add intergenic as valid genome minus gene bodies")
    parser.add_argument("--valid-bed", type=Path, help="Optional valid genome BED")
    parser.add_argument("--bin-size", type=int, default=1_000_000)
    parser.add_argument("--n-permutations", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--out-prefix", required=True, type=Path)
    parser.add_argument("--chroms", nargs="+", help="Restrict analysis to these chromosomes")
    parser.add_argument("--min-arm", type=float, help="Filter calls by min_arm_len if present, else mean_arm_len")
    parser.add_argument("--min-identity", type=float, help="Filter calls by identity")
    parser.add_argument("--chunksize", type=int, default=500_000)
    parser.add_argument("--no-binned-plot", action="store_true")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    os.environ.setdefault("MPLCONFIGDIR", str(args.out_prefix.parent / ".matplotlib"))
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    chroms = set(args.chroms) if args.chroms else None
    genome_sizes = read_genome_sizes(args.genome_sizes, chroms)

    if args.valid_bed:
        log(f"Loading valid genome BED: {args.valid_bed}")
        valid = load_bed(args.valid_bed, genome_sizes, chroms)
    else:
        valid = build_whole_genome_intervals(genome_sizes)

    ir_merged, stats = load_and_merge_ir_arms(
        args.ir_tsv,
        genome_sizes,
        chroms,
        args.min_arm,
        args.min_identity,
        args.chunksize,
    )
    write_bed(ir_merged, args.out_prefix.with_suffix(".ir_arms.merged.bed"), "DWIRF_IR_arm_union")
    write_stats(stats, args.out_prefix)

    ir_valid = apply_valid(ir_merged, valid, genome_sizes)

    log("Computing binned coverage")
    bins = binned_coverage(ir_valid, valid, genome_sizes, args.bin_size)
    bins.to_csv(args.out_prefix.with_suffix(".binned_ir_arm_coverage.tsv"), sep="\t", index=False)
    chromosome_summary(ir_valid, valid, genome_sizes).to_csv(
        args.out_prefix.with_suffix(".chromosome_ir_arm_coverage.tsv"), sep="\t", index=False
    )

    annotations = parse_annotation_args(args.annotation, genome_sizes, chroms)
    if args.gff:
        log(f"Deriving RefSeq annotations from GFF: {args.gff}")
        derived = derive_refseq_annotations_from_gff(args.gff, genome_sizes, valid, args.include_intergenic)
        annotations.update(derived)
        derived_dir = args.out_prefix.parent / "derived_annotations"
        for name, intervals in derived.items():
            write_bed(intervals, derived_dir / f"{name}.bed", name)
    if not annotations:
        raise ValueError("No annotations provided. Use --annotation NAME BED and/or --gff.")

    log("Computing observed annotation enrichment")
    observed = enrichment_rows(ir_valid, annotations, valid, genome_sizes)
    observed.to_csv(args.out_prefix.with_suffix(".annotation_enrichment.tsv"), sep="\t", index=False)

    log(f"Running {args.n_permutations} circular-shift permutations")
    perm_rows, perm_summary = run_permutations(
        ir_merged, annotations, valid, genome_sizes, observed, args.n_permutations, args.seed
    )
    perm_rows.to_csv(
        args.out_prefix.with_suffix(".annotation_enrichment_permutations.tsv"), sep="\t", index=False
    )
    if not perm_summary.empty:
        perm_summary.to_csv(
            args.out_prefix.with_suffix(".annotation_enrichment_permutation_summary.tsv"),
            sep="\t",
            index=False,
        )

    plot_enrichment(observed, perm_summary, args.out_prefix)
    if not args.no_binned_plot:
        plot_binned_coverage(bins, genome_sizes, args.out_prefix)

    log(f"Done: {args.out_prefix}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
