#!/usr/bin/env python3
"""Compare curated chrY IRs with retained full-genome DW-IRF calls.

Curated input is the pairable T2T/CHM13 chrY validation table. If hg38
curated intervals are added later, handle the liftover before writing the
same t2t-coordinate schema consumed here.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "experiments" / "t2t-chrY_curated_IR_detection"
CURATED_TSV = (
    ROOT
    / "experiments"
    / "t2t_chry_curated_ir_validation"
    / "results"
    / "curated_ir_validation.tsv"
)
UNPAIRABLE_TSV = (
    ROOT
    / "experiments"
    / "t2t_chry_curated_ir_validation"
    / "results"
    / "unpairable_curated_bed_rows.tsv"
)
SWEEP_TSV = (
    ROOT
    / "experiments"
    / "t2t_full_genome_sweep"
    / "dup_cache_only"
    / "chrY"
    / "tables"
    / "all_arm1000_contained_filtered_compact.tsv"
)

ARM_OVERLAP_THRESHOLD = 0.80
CALLS_PER_PAGE = 80
MAX_PLOTTED_CALLS_PER_CURATED_IR = 80
OVERLAP_INDEX_BIN_BP = 100_000


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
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
    """Return best partial overlap of found arms with curated arms.

    Same-side pairing requires found left vs curated left and found right vs
    curated right. Swapped pairing is also allowed to avoid depending on arm
    ordering conventions. The returned overlap bp are always keyed to curated
    left and curated right arms.
    """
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
    """Fraction of candidate arms overlapped by a kept call.

    Arm pairing is same-side first, with a swapped fallback. The max of those
    two pairings is used so the filter is robust to arm ordering differences.
    """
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
        if suppressor:
            out = dict(row)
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
            out = dict(row)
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
            left_interval = (
                max(left_start, int(row["right_start"])),
                min(left_end, int(row["right_end"])),
            )
            right_interval = (
                max(right_start, int(row["left_start"])),
                min(right_end, int(row["left_end"])),
            )
        else:
            left_interval = (
                max(left_start, int(row["left_start"])),
                min(left_end, int(row["left_end"])),
            )
            right_interval = (
                max(right_start, int(row["right_start"])),
                min(right_end, int(row["right_end"])),
            )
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
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    curated_in = read_tsv(CURATED_TSV)
    sweep_in = read_tsv(SWEEP_TSV)

    curated_rows: list[dict[str, object]] = []
    for row in curated_in:
        left_start = int(row["left_start"])
        left_end = int(row["left_end"])
        right_start = int(row["right_start"])
        right_end = int(row["right_end"])
        span_start = min(left_start, right_start)
        span_end = max(left_end, right_end)
        span_len = span_end - span_start
        pad = max(10_000, int(span_len * 0.05))
        curated_rows.append(
            {
                "official_ir_id": row["official_ir_id"],
                "chrom": row["chrom"],
                "source_assembly": "t2t_chm13v2_hs1",
                "liftover_status": "not_applied_already_t2t",
                "left_start": left_start,
                "left_end": left_end,
                "right_start": right_start,
                "right_end": right_end,
                "left_len": int(row["left_len"]),
                "right_len": int(row["right_len"]),
                "mean_arm_len": (int(row["left_len"]) + int(row["right_len"])) / 2,
                "spacer_len": int(row["spacer_len"]),
                "span_start": span_start,
                "span_end": span_end,
                "plot_start": max(0, span_start - pad),
                "plot_end": span_end + pad,
                "classification": row["classification"],
                "identity": row["identity"],
                "indel_fraction": row["indel_fraction"],
            }
        )

    sweep_rows: list[dict[str, object]] = []
    for row in sweep_in:
        parsed = dict(row)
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
            parsed[key] = int(float(parsed[key]))
        for key in ("mean_arm_len", "identity", "indel_pct", "score"):
            parsed[key] = float(parsed[key])
        sweep_rows.append(parsed)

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
            overlap_bp = curated_left_overlap_bp + curated_right_overlap_bp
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
                    "overlap_with_curated_arms_bp": overlap_bp,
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
                "curated_span_start": curated["span_start"],
                "curated_span_end": curated["span_end"],
                "curated_left_len": curated["left_len"],
                "curated_right_len": curated["right_len"],
                "curated_spacer_len": curated["spacer_len"],
                "curated_identity": curated["identity"],
                "curated_indel_fraction": curated["indel_fraction"],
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
        "curated_span_start",
        "curated_span_end",
        "curated_left_len",
        "curated_right_len",
        "curated_spacer_len",
        "curated_identity",
        "curated_indel_fraction",
        "overlapping_sweep_calls_before_80pct_filter",
        "sweep_calls_kept_after_80pct_filter",
        "sweep_calls_plotted_top_n",
        "sweep_calls_removed_by_80pct_filter",
        "top_ir_union_coverage_left_arm_bp",
        "top_ir_union_coverage_right_arm_bp",
        "top_ir_union_coverage_left_arm_pct",
        "top_ir_union_coverage_right_arm_pct",
        "pages",
        "max_kept_mean_arm_len",
        "max_kept_min_arm_len",
    ]

    write_tsv(OUT / "curated_chry_ir_t2t_coordinates.tsv", curated_rows, curated_fields)
    write_tsv(OUT / "curated_chry_ir_overlapping_sweep_calls_unfiltered.tsv", overlap_rows, call_fields)
    write_tsv(OUT / "curated_chry_ir_overlapping_sweep_calls_80pct_arm_overlap_kept.tsv", kept_rows, call_fields)
    write_tsv(OUT / "curated_chry_ir_overlapping_sweep_calls_80pct_arm_overlap_removed.tsv", removed_rows, call_fields)
    write_tsv(OUT / "curated_chry_ir_overlap_summary.tsv", summary_rows, summary_fields)

    metadata = {
        "curated_input": str(CURATED_TSV),
        "unpairable_curated_bed_rows": str(UNPAIRABLE_TSV),
        "sweep_input": str(SWEEP_TSV),
        "curated_coordinate_source": "T2T/CHM13v2 hs1 validation table; no liftover needed for these rows",
        "arm_overlap_filter": (
            "Greedy longest-first. Remove a sweep call if either candidate arm has >80% overlap "
            "with either arm of an already kept larger call. This is an arm-level redundancy filter."
        ),
        "region_selection": (
            "A retained full-genome sweep call is included for a curated IR only if both of its arms "
            "partially overlap the curated IR arms. Same-side and swapped arm pairings are allowed."
        ),
        "calls_per_plot_page": CALLS_PER_PAGE,
        "max_plotted_calls_per_curated_ir": MAX_PLOTTED_CALLS_PER_CURATED_IR,
    }
    (OUT / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Wrote analysis tables to {OUT}")


if __name__ == "__main__":
    main()
