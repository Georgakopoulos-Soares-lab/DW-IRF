#!/usr/bin/env python3
"""Compare hg38 chrY curated palindrome/IR loci with hg38 DW-IRF calls.

The P1-P8 rows use GRCh38 chrY coordinates from published MSY/palindrome
coordinate tables and the local P1 literature audit. The IR1-IR4 rows are
hg38-locus proxies selected from the local hg38 DW-IRF sweep because the
original hg38 curated IR annotation table is not present in this checkout.
No T2T-to-hg38 liftover is used here.
"""
from __future__ import annotations

import csv
import json
import tarfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "experiments" / "hg38-chrY_curated_IR_detection"
PAPER_DATA = ROOT / "figures/data" / "curated_chry" / "data"
HG38_SWEEP_TAR = (
    ROOT
    / "experiments"
    / "hg38_full_genome_sweep_vista_20260730"
    / "hg38_ir_tables_and_fai_20260828.tar.gz"
)
HG38_SWEEP_MEMBER = "dup_cache_only/chrY/tables/all_arm1000_contained_filtered_compact.tsv"

ARM_OVERLAP_THRESHOLD = 0.80
CALLS_PER_PAGE = 80
MAX_PLOTTED_CALLS_PER_CURATED_IR = 80
OVERLAP_INDEX_BIN_BP = 100_000


CURATED_ROWS = [
    {
        "official_ir_id": "IR3",
        "left_start": 6_362_052,
        "left_end": 6_478_694,
        "right_start": 9_686_021,
        "right_end": 9_802_672,
        "classification": "hg38_sweep_locus_proxy",
        "coordinate_source": "local hg38 DW-IRF sweep, retained call D3208000_LINE3",
        "coordinate_note": "Proxy for the named IR3 locus; original hg38 curated annotation table was not present.",
    },
    {
        "official_ir_id": "IR1",
        "left_start": 7_604_418,
        "left_end": 7_640_379,
        "right_start": 22_690_699,
        "right_end": 22_726_694,
        "classification": "hg38_sweep_locus_proxy",
        "coordinate_source": "local hg38 DW-IRF sweep, retained call D15054000_LINE6",
        "coordinate_note": "Proxy for the named IR1 locus; Lange et al. describe IR1 as an inter-arm Yp/Yq repeat, but exact GRCh38 arm BED was not recoverable locally.",
    },
    {
        "official_ir_id": "IR4",
        "left_start": 9_135_344,
        "left_end": 9_187_309,
        "right_start": 21_677_507,
        "right_end": 21_728_914,
        "classification": "hg38_sweep_locus_proxy",
        "coordinate_source": "local hg38 DW-IRF sweep, retained call D12496000_LINE7",
        "coordinate_note": "Proxy for the named IR4 locus; GRCh38 IR4 contains unresolved/gapped sequence in published descriptions.",
    },
    {
        "official_ir_id": "P8",
        "left_start": 13_983_907,
        "left_end": 14_019_805,
        "right_start": 14_022_937,
        "right_end": 14_058_733,
        "classification": "published_grch38_palindrome",
        "coordinate_source": "Gudmundsdottir 2023 thesis Supplementary Table 1, GRCh38 MSY coordinates",
        "coordinate_note": "P8_1/P8_2 palindromic intervals.",
    },
    {
        "official_ir_id": "P7",
        "left_start": 15_874_594,
        "left_end": 15_883_716,
        "right_start": 15_895_917,
        "right_end": 15_905_214,
        "classification": "published_grch38_palindrome",
        "coordinate_source": "Gudmundsdottir 2023 thesis Supplementary Table 1, GRCh38 MSY coordinates",
        "coordinate_note": "P7_1/P7_2 palindromic intervals.",
    },
    {
        "official_ir_id": "P6",
        "left_start": 16_159_394,
        "left_end": 16_269_778,
        "right_start": 16_315_628,
        "right_end": 16_425_965,
        "classification": "published_grch38_palindrome",
        "coordinate_source": "Gudmundsdottir 2023 thesis Supplementary Table 1, GRCh38 MSY coordinates",
        "coordinate_note": "P6_1/P6_2 palindromic intervals.",
    },
    {
        "official_ir_id": "P5",
        "left_start": 17_455_477,
        "left_end": 17_951_464,
        "right_start": 17_954_445,
        "right_end": 18_450_041,
        "classification": "published_grch38_palindrome",
        "coordinate_source": "Gudmundsdottir 2023 thesis Supplementary Table 1, GRCh38 MSY coordinates",
        "coordinate_note": "P5_1/P5_2 palindromic intervals.",
    },
    {
        "official_ir_id": "P4",
        "left_start": 18_450_042,
        "left_end": 18_640_458,
        "right_start": 18_679_913,
        "right_end": 18_870_334,
        "classification": "published_grch38_palindrome",
        "coordinate_source": "Gudmundsdottir 2023 thesis Supplementary Table 1, GRCh38 MSY coordinates",
        "coordinate_note": "P4_1/P4_2 palindromic intervals.",
    },
    {
        "official_ir_id": "IR2",
        "left_start": 21_500_644,
        "left_end": 21_572_594,
        "right_start": 21_856_835,
        "right_end": 21_928_830,
        "classification": "hg38_sweep_locus_proxy",
        "coordinate_source": "local hg38 DW-IRF sweep, retained call D306000_LINE59",
        "coordinate_note": "Proxy for the named IR2 locus; original hg38 curated annotation table was not present.",
    },
    {
        "official_ir_id": "P3",
        "left_start": 21_925_735,
        "left_end": 22_208_945,
        "right_start": 22_377_470,
        "right_end": 22_661_887,
        "classification": "published_grch38_palindrome",
        "coordinate_source": "Gudmundsdottir 2023 thesis Supplementary Table 1, GRCh38 MSY coordinates",
        "coordinate_note": "P3_1/P3_2 palindromic intervals.",
    },
    {
        "official_ir_id": "P2",
        "left_start": 23_061_324,
        "left_end": 23_207_969,
        "right_start": 23_207_970,
        "right_end": 23_358_921,
        "classification": "published_grch38_palindrome",
        "coordinate_source": "Gudmundsdottir 2023 thesis Supplementary Table 1, GRCh38 MSY coordinates",
        "coordinate_note": "P2_1/P2_2 palindromic intervals.",
    },
    {
        "official_ir_id": "P1",
        "left_start": 23_359_751,
        "left_end": 24_822_589,
        "right_start": 24_824_725,
        "right_end": 26_311_317,
        "classification": "published_grch38_palindrome",
        "coordinate_source": "local literature P1 BED; paper_data validation uses these hg38 literature P1 arm boundaries",
        "coordinate_note": "Kept consistent with experiments/chry_p1_lit_validation/hg38_p1_lit_intervals.bed.",
    },
]


def read_sweep_rows() -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with tarfile.open(HG38_SWEEP_TAR, "r:gz") as tar:
        member = tar.extractfile(HG38_SWEEP_MEMBER)
        if member is None:
            raise FileNotFoundError(HG38_SWEEP_MEMBER)
        text_rows = (line.decode() for line in member)
        for row in csv.DictReader(text_rows, delimiter="\t"):
            parsed: dict[str, object] = dict(row)
            for key in (
                "left_start",
                "left_end",
                "right_start",
                "right_end",
                "arm_len_left",
                "arm_len_right",
                "min_arm_len",
                "spacer_len",
                "D",
                "W",
                "interval_size",
            ):
                parsed[key] = int(float(str(parsed[key])))
            for key in ("mean_arm_len", "identity", "indel_pct", "score"):
                parsed[key] = float(str(parsed[key]))
            rows.append(parsed)
    return rows


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def interval_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def curated_arm_overlaps(
    row: dict[str, object],
    curated_left_start: int,
    curated_left_end: int,
    curated_right_start: int,
    curated_right_end: int,
) -> tuple[int, int, int, int, str]:
    same_left = interval_overlap(
        int(row["left_start"]), int(row["left_end"]), curated_left_start, curated_left_end
    )
    same_right = interval_overlap(
        int(row["right_start"]), int(row["right_end"]), curated_right_start, curated_right_end
    )
    swap_left = interval_overlap(
        int(row["left_start"]), int(row["left_end"]), curated_right_start, curated_right_end
    )
    swap_right = interval_overlap(
        int(row["right_start"]), int(row["right_end"]), curated_left_start, curated_left_end
    )
    if min(swap_left, swap_right) > min(same_left, same_right):
        return swap_right, swap_left, swap_left, swap_right, "swapped"
    return same_left, same_right, same_left, same_right, "same_side"


def arm_overlap_fraction(candidate: dict[str, object], kept: dict[str, object]) -> tuple[float, float]:
    c_left_len = max(1, int(candidate["left_end"]) - int(candidate["left_start"]))
    c_right_len = max(1, int(candidate["right_end"]) - int(candidate["right_start"]))
    same_left = interval_overlap(
        int(candidate["left_start"]), int(candidate["left_end"]), int(kept["left_start"]), int(kept["left_end"])
    ) / c_left_len
    same_right = interval_overlap(
        int(candidate["right_start"]), int(candidate["right_end"]), int(kept["right_start"]), int(kept["right_end"])
    ) / c_right_len
    swap_left = interval_overlap(
        int(candidate["left_start"]), int(candidate["left_end"]), int(kept["right_start"]), int(kept["right_end"])
    ) / c_left_len
    swap_right = interval_overlap(
        int(candidate["right_start"]), int(candidate["right_end"]), int(kept["left_start"]), int(kept["left_end"])
    ) / c_right_len
    if min(swap_left, swap_right) > min(same_left, same_right):
        return swap_left, swap_right
    return same_left, same_right


def max_single_arm_overlap_fraction(candidate: dict[str, object], kept: dict[str, object]) -> float:
    fractions: list[float] = []
    for candidate_start_key, candidate_end_key in (("left_start", "left_end"), ("right_start", "right_end")):
        candidate_len = max(1, int(candidate[candidate_end_key]) - int(candidate[candidate_start_key]))
        for kept_start_key, kept_end_key in (("left_start", "left_end"), ("right_start", "right_end")):
            fractions.append(
                interval_overlap(
                    int(candidate[candidate_start_key]),
                    int(candidate[candidate_end_key]),
                    int(kept[kept_start_key]),
                    int(kept[kept_end_key]),
                )
                / candidate_len
            )
    return max(fractions) if fractions else 0.0


def greedy_arm_overlap_filter(rows: list[dict[str, object]]) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    sorted_rows = sorted(
        rows,
        key=lambda r: (-float(r["mean_arm_len"]), -float(r["score"]), int(r["left_start"]), int(r["right_start"])),
    )
    kept: list[dict[str, object]] = []
    removed: list[dict[str, object]] = []
    left_bins: dict[int, set[int]] = {}
    right_bins: dict[int, set[int]] = {}

    def bins_for(start: int, end: int) -> range:
        return range(start // OVERLAP_INDEX_BIN_BP, (max(start, end - 1) // OVERLAP_INDEX_BIN_BP) + 1)

    def add_to_index(row: dict[str, object], kept_index: int) -> None:
        for bin_id in bins_for(int(row["left_start"]), int(row["left_end"])):
            left_bins.setdefault(bin_id, set()).add(kept_index)
        for bin_id in bins_for(int(row["right_start"]), int(row["right_end"])):
            right_bins.setdefault(bin_id, set()).add(kept_index)

    def candidates_from_index(row: dict[str, object]) -> list[int]:
        candidate_ids: set[int] = set()
        for bin_id in bins_for(int(row["left_start"]), int(row["left_end"])):
            candidate_ids.update(left_bins.get(bin_id, ()))
            candidate_ids.update(right_bins.get(bin_id, ()))
        for bin_id in bins_for(int(row["right_start"]), int(row["right_end"])):
            candidate_ids.update(left_bins.get(bin_id, ()))
            candidate_ids.update(right_bins.get(bin_id, ()))
        return sorted(candidate_ids)

    for row in sorted_rows:
        suppressor = None
        suppress_fracs = (0.0, 0.0)
        suppress_max_single_arm_frac = 0.0
        for kept_index in candidates_from_index(row):
            kept_row = kept[kept_index]
            left_frac, right_frac = arm_overlap_fraction(row, kept_row)
            max_single_arm_frac = max_single_arm_overlap_fraction(row, kept_row)
            if max_single_arm_frac > ARM_OVERLAP_THRESHOLD:
                suppressor = kept_row
                suppress_fracs = (left_frac, right_frac)
                suppress_max_single_arm_frac = max_single_arm_frac
                break
        out = dict(row)
        if suppressor:
            out.update(
                {
                    "post_region_filter_status": "removed_by_80pct_single_arm_overlap",
                    "overlap_filter_suppressing_call_id": suppressor["raw_call_id"],
                    "overlap_filter_left_arm_fraction": f"{suppress_fracs[0]:.6f}",
                    "overlap_filter_right_arm_fraction": f"{suppress_fracs[1]:.6f}",
                    "overlap_filter_max_single_arm_fraction": f"{suppress_max_single_arm_frac:.6f}",
                }
            )
            removed.append(out)
        else:
            out.update(
                {
                    "post_region_filter_status": "kept",
                    "overlap_filter_suppressing_call_id": "",
                    "overlap_filter_left_arm_fraction": "",
                    "overlap_filter_right_arm_fraction": "",
                    "overlap_filter_max_single_arm_fraction": "",
                }
            )
            kept.append(out)
            add_to_index(out, len(kept) - 1)
    return kept, removed


def union_bp(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0
    intervals = sorted((start, end) for start, end in intervals if end > start)
    if not intervals:
        return 0
    total = 0
    cur_start, cur_end = intervals[0]
    for start, end in intervals[1:]:
        if start <= cur_end:
            cur_end = max(cur_end, end)
        else:
            total += cur_end - cur_start
            cur_start, cur_end = start, end
    total += cur_end - cur_start
    return total


def curated_arm_union_coverage(curated: dict[str, object], rows: list[dict[str, object]]) -> dict[str, object]:
    left_start = int(curated["left_start"])
    left_end = int(curated["left_end"])
    right_start = int(curated["right_start"])
    right_end = int(curated["right_end"])
    left_len = max(1, left_end - left_start)
    right_len = max(1, right_end - right_start)
    left_intervals: list[tuple[int, int]] = []
    right_intervals: list[tuple[int, int]] = []
    for row in rows:
        if row.get("curated_arm_pairing") == "swapped":
            left_interval = (max(left_start, int(row["right_start"])), min(left_end, int(row["right_end"])))
            right_interval = (max(right_start, int(row["left_start"])), min(right_end, int(row["left_end"])))
        else:
            left_interval = (max(left_start, int(row["left_start"])), min(left_end, int(row["left_end"])))
            right_interval = (max(right_start, int(row["right_start"])), min(right_end, int(row["right_end"])))
        if left_interval[1] > left_interval[0]:
            left_intervals.append(left_interval)
        if right_interval[1] > right_interval[0]:
            right_intervals.append(right_interval)
    left_union = union_bp(left_intervals)
    right_union = union_bp(right_intervals)
    return {
        "top_ir_union_coverage_left_arm_bp": left_union,
        "top_ir_union_coverage_right_arm_bp": right_union,
        "top_ir_union_coverage_left_arm_pct": f"{100 * left_union / left_len:.4f}",
        "top_ir_union_coverage_right_arm_pct": f"{100 * right_union / right_len:.4f}",
        "top_ir_union_coverage_mean_arm_pct": f"{(100 * left_union / left_len + 100 * right_union / right_len) / 2:.4f}",
    }


def curated_output_rows() -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for row in CURATED_ROWS:
        left_len = int(row["left_end"]) - int(row["left_start"])
        right_len = int(row["right_end"]) - int(row["right_start"])
        span_start = min(int(row["left_start"]), int(row["right_start"]))
        span_end = max(int(row["left_end"]), int(row["right_end"]))
        span_len = span_end - span_start
        pad = max(10_000, int(span_len * 0.05))
        rows.append(
            {
                **row,
                "chrom": "chrY",
                "source_assembly": "GRCh38/hg38",
                "liftover_status": "not_applied_hg38_source_or_proxy",
                "left_len": left_len,
                "right_len": right_len,
                "mean_arm_len": (left_len + right_len) / 2,
                "spacer_len": int(row["right_start"]) - int(row["left_end"]),
                "span_start": span_start,
                "span_end": span_end,
                "plot_start": max(0, span_start - pad),
                "plot_end": span_end + pad,
                "identity": "",
                "indel_fraction": "",
            }
        )
    return rows


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    PAPER_DATA.mkdir(parents=True, exist_ok=True)

    curated_rows = curated_output_rows()
    sweep_rows = read_sweep_rows()

    overlap_rows: list[dict[str, object]] = []
    kept_rows: list[dict[str, object]] = []
    removed_rows: list[dict[str, object]] = []
    summary_rows: list[dict[str, object]] = []

    for curated in curated_rows:
        region_calls = []
        for call in sweep_rows:
            if call["chrom"] != curated["chrom"]:
                continue
            (
                curated_left_overlap_bp,
                curated_right_overlap_bp,
                found_left_overlap_bp,
                found_right_overlap_bp,
                curated_arm_pairing,
            ) = curated_arm_overlaps(
                call,
                int(curated["left_start"]),
                int(curated["left_end"]),
                int(curated["right_start"]),
                int(curated["right_end"]),
            )
            if curated_left_overlap_bp <= 0 or curated_right_overlap_bp <= 0:
                continue
            curated_left_len = max(1, int(curated["left_end"]) - int(curated["left_start"]))
            curated_right_len = max(1, int(curated["right_end"]) - int(curated["right_start"]))
            out = dict(call)
            out.update(
                {
                    "official_ir_id": curated["official_ir_id"],
                    "curated_span_start": curated["span_start"],
                    "curated_span_end": curated["span_end"],
                    "curated_left_start": curated["left_start"],
                    "curated_left_end": curated["left_end"],
                    "curated_right_start": curated["right_start"],
                    "curated_right_end": curated["right_end"],
                    "curated_arm_pairing": curated_arm_pairing,
                    "curated_left_arm_covered_by_this_ir_bp": curated_left_overlap_bp,
                    "curated_right_arm_covered_by_this_ir_bp": curated_right_overlap_bp,
                    "curated_left_arm_pct_covered_by_this_ir": f"{100 * curated_left_overlap_bp / curated_left_len:.4f}",
                    "curated_right_arm_pct_covered_by_this_ir": f"{100 * curated_right_overlap_bp / curated_right_len:.4f}",
                    "found_left_arm_overlap_with_curated_arm_bp": found_left_overlap_bp,
                    "found_right_arm_overlap_with_curated_arm_bp": found_right_overlap_bp,
                    "overlap_with_curated_arms_bp": curated_left_overlap_bp + curated_right_overlap_bp,
                }
            )
            region_calls.append(out)

        kept, removed = greedy_arm_overlap_filter(region_calls)
        top_kept = kept[:MAX_PLOTTED_CALLS_PER_CURATED_IR]
        for i, row in enumerate(top_kept, start=1):
            row["plot_rank"] = i
            row["plot_page"] = (i - 1) // CALLS_PER_PAGE + 1
        union_coverage = curated_arm_union_coverage(curated, top_kept)
        overlap_rows.extend(region_calls)
        kept_rows.extend(top_kept)
        removed_rows.extend(removed)
        summary_rows.append(
            {
                "official_ir_id": curated["official_ir_id"],
                "classification": curated["classification"],
                "coordinate_source": curated["coordinate_source"],
                "coordinate_note": curated["coordinate_note"],
                "curated_span_start": curated["span_start"],
                "curated_span_end": curated["span_end"],
                "curated_left_len": curated["left_len"],
                "curated_right_len": curated["right_len"],
                "curated_spacer_len": curated["spacer_len"],
                "overlapping_sweep_calls_before_80pct_filter": len(region_calls),
                "sweep_calls_kept_after_80pct_filter": len(kept),
                "sweep_calls_plotted_top_n": min(len(kept), MAX_PLOTTED_CALLS_PER_CURATED_IR),
                "sweep_calls_removed_by_80pct_filter": len(removed),
                **union_coverage,
                "pages": max(1, (min(len(kept), MAX_PLOTTED_CALLS_PER_CURATED_IR) + CALLS_PER_PAGE - 1) // CALLS_PER_PAGE),
                "max_kept_mean_arm_len": max((float(r["mean_arm_len"]) for r in kept), default=0),
                "max_kept_min_arm_len": max((int(r["min_arm_len"]) for r in kept), default=0),
            }
        )

    curated_fields = [
        "official_ir_id",
        "chrom",
        "source_assembly",
        "liftover_status",
        "left_start",
        "left_end",
        "right_start",
        "right_end",
        "left_len",
        "right_len",
        "mean_arm_len",
        "spacer_len",
        "span_start",
        "span_end",
        "plot_start",
        "plot_end",
        "classification",
        "identity",
        "indel_fraction",
        "coordinate_source",
        "coordinate_note",
    ]
    call_fields = [
        "official_ir_id",
        "post_region_filter_status",
        "overlap_filter_suppressing_call_id",
        "overlap_filter_left_arm_fraction",
        "overlap_filter_right_arm_fraction",
        "overlap_filter_max_single_arm_fraction",
        "plot_page",
        "plot_rank",
        "raw_call_id",
        "D",
        "W",
        "interval_size",
        "chrom",
        "left_start",
        "left_end",
        "right_start",
        "right_end",
        "arm_len_left",
        "arm_len_right",
        "min_arm_len",
        "mean_arm_len",
        "spacer_len",
        "identity",
        "indel_pct",
        "score",
        "orientation",
        "source_run",
        "source_line_id",
        "contained_filter_status",
        "curated_span_start",
        "curated_span_end",
        "curated_left_start",
        "curated_left_end",
        "curated_right_start",
        "curated_right_end",
        "curated_arm_pairing",
        "curated_left_arm_covered_by_this_ir_bp",
        "curated_right_arm_covered_by_this_ir_bp",
        "curated_left_arm_pct_covered_by_this_ir",
        "curated_right_arm_pct_covered_by_this_ir",
        "found_left_arm_overlap_with_curated_arm_bp",
        "found_right_arm_overlap_with_curated_arm_bp",
        "overlap_with_curated_arms_bp",
    ]
    summary_fields = [
        "official_ir_id",
        "classification",
        "coordinate_source",
        "coordinate_note",
        "curated_span_start",
        "curated_span_end",
        "curated_left_len",
        "curated_right_len",
        "curated_spacer_len",
        "overlapping_sweep_calls_before_80pct_filter",
        "sweep_calls_kept_after_80pct_filter",
        "sweep_calls_plotted_top_n",
        "sweep_calls_removed_by_80pct_filter",
        "top_ir_union_coverage_left_arm_bp",
        "top_ir_union_coverage_right_arm_bp",
        "top_ir_union_coverage_left_arm_pct",
        "top_ir_union_coverage_right_arm_pct",
        "top_ir_union_coverage_mean_arm_pct",
        "pages",
        "max_kept_mean_arm_len",
        "max_kept_min_arm_len",
    ]

    write_tsv(OUT / "curated_chry_ir_hg38_coordinates.tsv", curated_rows, curated_fields)
    write_tsv(OUT / "curated_chry_ir_hg38_overlapping_sweep_calls_unfiltered.tsv", overlap_rows, call_fields)
    write_tsv(OUT / "curated_chry_ir_hg38_overlapping_sweep_calls_80pct_arm_overlap_kept.tsv", kept_rows, call_fields)
    write_tsv(OUT / "curated_chry_ir_hg38_overlapping_sweep_calls_80pct_arm_overlap_removed.tsv", removed_rows, call_fields)
    write_tsv(OUT / "curated_chry_ir_hg38_overlap_summary.tsv", summary_rows, summary_fields)
    write_tsv(PAPER_DATA / "curated_ir_hg38_coordinates.tsv", curated_rows, curated_fields)
    write_tsv(PAPER_DATA / "curated_ir_hg38_recovery.tsv", summary_rows, summary_fields)
    write_tsv(PAPER_DATA / "retained_ir_matches_hg38.tsv", kept_rows, call_fields)

    metadata = {
        "curated_coordinate_output": str(PAPER_DATA / "curated_ir_hg38_coordinates.tsv"),
        "paper_summary_output": str(PAPER_DATA / "curated_ir_hg38_recovery.tsv"),
        "paper_retained_matches_output": str(PAPER_DATA / "retained_ir_matches_hg38.tsv"),
        "sweep_input": str(HG38_SWEEP_TAR) + "::" + HG38_SWEEP_MEMBER,
        "coordinate_policy": "No T2T-to-hg38 liftover was used. P1-P8 use published/local hg38 coordinates; IR1-IR4 are marked hg38 sweep proxies because the original hg38 curated IR table is absent.",
        "arm_overlap_filter": (
            "Greedy longest-first. Remove a sweep call if either candidate arm has >80% overlap "
            "with either arm of an already kept larger call."
        ),
        "region_selection": (
            "A hg38 sweep call is included for a curated IR only if both of its arms partially overlap "
            "the curated IR arms. Same-side and swapped arm pairings are allowed."
        ),
        "calls_per_plot_page": CALLS_PER_PAGE,
        "max_plotted_calls_per_curated_ir": MAX_PLOTTED_CALLS_PER_CURATED_IR,
    }
    (OUT / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Wrote hg38 curated chrY analysis tables to {OUT}")


if __name__ == "__main__":
    main()
