#!/usr/bin/env python3
"""Compute arm-specific repeat substrate composition for one chromosome."""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
import tempfile
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import pandas as pd


TE_CLASSES = {"SINE", "LINE", "LTR", "DNA", "Retroposon", "RC"}
PRIMARY_THRESHOLDS = (0.25, 0.50, 0.75)


def merge_bp(intervals: list[tuple[int, int]]) -> int:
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


def overlap_bp(a: tuple[int, int], b: tuple[int, int]) -> int:
    return max(0, min(a[1], b[1]) - max(a[0], b[0]))


def write_arms_bed(ir_df: pd.DataFrame, path: Path) -> None:
    with path.open("w") as out:
        for row in ir_df.itertuples(index=False):
            ir_id = row.ir_id
            chrom = row.chrom
            left_start = int(row.left_start) - 1
            left_end = int(row.left_end)
            right_start = int(row.right_start) - 1
            right_end = int(row.right_end)
            out.write(f"{chrom}\t{left_start}\t{left_end}\t{ir_id}\tL\t{row.arm_len_left}\n")
            out.write(f"{chrom}\t{right_start}\t{right_end}\t{ir_id}\tR\t{row.arm_len_right}\n")


def finalize_rmsk_arm(state: dict[str, object]) -> dict[str, object]:
    arm_len = int(state["arm_len"])
    any_bp = merge_bp(state["any_intervals"])
    class_bp = {label: merge_bp(vals) for label, vals in state["class_intervals"].items()}
    family_bp = {label: merge_bp(vals) for label, vals in state["family_intervals"].items()}
    subfamily_bp = {label: merge_bp(vals) for label, vals in state["subfamily_intervals"].items()}
    te_family_bp = {label: merge_bp(vals) for label, vals in state["te_family_intervals"].items()}
    te_subfamily_bp = {label: merge_bp(vals) for label, vals in state["te_subfamily_intervals"].items()}
    return {
        "arm_len": arm_len,
        "repeat_fraction": any_bp / arm_len if arm_len else math.nan,
        "class_fraction": {k: v / arm_len for k, v in class_bp.items()},
        "family_fraction": {k: v / arm_len for k, v in family_bp.items()},
        "subfamily_fraction": {k: v / arm_len for k, v in subfamily_bp.items()},
        "te_family_fraction": {k: v / arm_len for k, v in te_family_bp.items()},
        "te_subfamily_fraction": {k: v / arm_len for k, v in te_subfamily_bp.items()},
        "family_presence": state["family_presence"],
        "subfamily_presence": state["subfamily_presence"],
    }


def collect_rmsk(arms_bed: Path, rmsk_bed: Path) -> dict[str, dict[str, dict[str, object]]]:
    cmd = ["bedtools", "intersect", "-a", str(arms_bed), "-b", str(rmsk_bed), "-wao"]
    proc = subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE)
    assert proc.stdout is not None
    arm_summaries: dict[str, dict[str, dict[str, object]]] = defaultdict(dict)
    current_key = None
    state = None

    def empty_state(fields: list[str]) -> dict[str, object]:
        return {
            "ir_id": fields[3],
            "side": fields[4],
            "arm_start": int(fields[1]),
            "arm_end": int(fields[2]),
            "arm_len": int(float(fields[5])),
            "any_intervals": [],
            "class_intervals": defaultdict(list),
            "family_intervals": defaultdict(list),
            "subfamily_intervals": defaultdict(list),
            "te_family_intervals": defaultdict(list),
            "te_subfamily_intervals": defaultdict(list),
            "family_presence": defaultdict(set),
            "subfamily_presence": defaultdict(set),
        }

    def flush() -> None:
        if state is None:
            return
        summary = finalize_rmsk_arm(state)
        arm_summaries[state["ir_id"]][state["side"]] = summary

    for line in proc.stdout:
        fields = line.rstrip("\n").split("\t")
        key = (fields[3], fields[4])
        if key != current_key:
            flush()
            current_key = key
            state = empty_state(fields)
        overlap = int(fields[-1])
        if overlap <= 0:
            continue
        b = fields[6:-1]
        if len(b) < 7 or b[0] == ".":
            continue
        arm_start, arm_end = int(fields[1]), int(fields[2])
        b_start, b_end = int(b[1]), int(b[2])
        seg = (max(arm_start, b_start), min(arm_end, b_end))
        if seg[1] <= seg[0]:
            continue
        name, rep_class, rep_family, strand = b[3], b[4], b[5], b[6]
        family_label = f"{rep_class}/{rep_family}"
        state["any_intervals"].append(seg)
        state["class_intervals"][rep_class].append(seg)
        state["family_intervals"][family_label].append(seg)
        state["subfamily_intervals"][name].append(seg)
        element_len = b_end - b_start
        arm_len = int(state["arm_len"])
        passes_element_filter = overlap >= 0.8 * min(element_len, arm_len)
        if rep_class in TE_CLASSES:
            state["te_family_intervals"][family_label].append(seg)
            state["te_subfamily_intervals"][name].append(seg)
            if passes_element_filter:
                state["family_presence"][family_label].add(strand)
                state["subfamily_presence"][name].add(strand)
    flush()
    if proc.wait() != 0:
        raise RuntimeError("bedtools intersect failed for RepeatMasker")
    return arm_summaries


def collect_simple_fraction(arms_bed: Path, annot_bed: Path) -> dict[str, dict[str, float]]:
    if not annot_bed.exists() or annot_bed.stat().st_size == 0:
        return defaultdict(lambda: {"L": 0.0, "R": 0.0})
    cmd = ["bedtools", "intersect", "-a", str(arms_bed), "-b", str(annot_bed), "-wao"]
    proc = subprocess.Popen(cmd, text=True, stdout=subprocess.PIPE)
    assert proc.stdout is not None
    out: dict[str, dict[str, float]] = defaultdict(dict)
    current_key = None
    intervals: list[tuple[int, int]] = []
    arm_len = 0

    def flush() -> None:
        if current_key is None:
            return
        ir_id, side = current_key
        out[ir_id][side] = merge_bp(intervals) / arm_len if arm_len else math.nan

    for line in proc.stdout:
        fields = line.rstrip("\n").split("\t")
        key = (fields[3], fields[4])
        if key != current_key:
            flush()
            current_key = key
            intervals = []
            arm_len = int(float(fields[5]))
        overlap = int(fields[-1])
        if overlap <= 0:
            continue
        b = fields[6:-1]
        if len(b) < 3 or b[0] == ".":
            continue
        arm_start, arm_end = int(fields[1]), int(fields[2])
        b_start, b_end = int(b[1]), int(b[2])
        seg = (max(arm_start, b_start), min(arm_end, b_end))
        if seg[1] > seg[0]:
            intervals.append(seg)
    flush()
    if proc.wait() != 0:
        raise RuntimeError(f"bedtools intersect failed for {annot_bed}")
    return out


def load_inverted_sedef_pairs(path: Path, chrom: str) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    if not path.exists():
        return []
    pairs = []
    with path.open() as inp:
        reader = csv.DictReader(inp, delimiter="\t")
        for row in reader:
            if row["block1_chrom"] != chrom or row["block2_chrom"] != chrom:
                continue
            if row["block1_strand"] == row["block2_strand"]:
                continue
            pairs.append(
                (
                    (int(row["block1_start"]), int(row["block1_end"])),
                    (int(row["block2_start"]), int(row["block2_end"])),
                )
            )
    return pairs


def build_pair_index(
    pairs: list[tuple[tuple[int, int], tuple[int, int]]]
) -> tuple[list[tuple[int, int, tuple[int, int], tuple[int, int]]], list[int]]:
    records = [(b1[0], b1[1], b1, b2) for b1, b2 in pairs]
    records.sort(key=lambda row: row[0])
    starts = [row[0] for row in records]
    return records, starts


def candidate_pairs(
    interval: tuple[int, int], records: list[tuple[int, int, tuple[int, int], tuple[int, int]]], starts: list[int]
) -> list[tuple[tuple[int, int], tuple[int, int]]]:
    limit = bisect_left(starts, interval[1])
    return [(b1, b2) for start, end, b1, b2 in records[:limit] if end > interval[0]]


def inverted_segdup_fractions(
    left: tuple[int, int],
    right: tuple[int, int],
    b1_index: tuple[list[tuple[int, int, tuple[int, int], tuple[int, int]]], list[int]],
    b2_index: tuple[list[tuple[int, int, tuple[int, int], tuple[int, int]]], list[int]],
) -> tuple[float, float]:
    left_segments = []
    right_segments = []
    records, starts = b1_index
    for b1, b2 in candidate_pairs(left, records, starts):
        if overlap_bp(right, b2):
            left_segments.append((max(left[0], b1[0]), min(left[1], b1[1])))
            right_segments.append((max(right[0], b2[0]), min(right[1], b2[1])))
    records, starts = b2_index
    for b2, b1 in candidate_pairs(left, records, starts):
        if overlap_bp(right, b1):
            left_segments.append((max(left[0], b2[0]), min(left[1], b2[1])))
            right_segments.append((max(right[0], b1[0]), min(right[1], b1[1])))
    left_len = left[1] - left[0]
    right_len = right[1] - right[0]
    return (
        merge_bp(left_segments) / left_len if left_len else math.nan,
        merge_bp(right_segments) / right_len if right_len else math.nan,
    )


def shared_score(left: dict[str, float], right: dict[str, float]) -> float:
    labels = set(left) | set(right)
    return min(1.0, sum(min(left.get(label, 0.0), right.get(label, 0.0)) for label in labels))


def best_shared(left: dict[str, float], right: dict[str, float]) -> tuple[str, float]:
    labels = set(left) | set(right)
    if not labels:
        return "", 0.0
    label, value = max(((label, min(left.get(label, 0.0), right.get(label, 0.0))) for label in labels), key=lambda x: x[1])
    return label, value


def opposite_strand_pair(left: dict[str, set[str]], right: dict[str, set[str]]) -> bool:
    for label in set(left) & set(right):
        if any(ls != rs for ls in left[label] for rs in right[label]):
            return True
    return False


def primary_class(row: dict[str, object], threshold: float) -> str:
    sat = min(row["satellite_fraction_L"], row["satellite_fraction_R"])
    inv_segdup = min(row["inverted_segdup_fraction_L"], row["inverted_segdup_fraction_R"])
    subfam = row["best_shared_te_subfamily_fraction"]
    rep_l = row["repeat_fraction_L"]
    rep_r = row["repeat_fraction_R"]
    if sat >= threshold:
        return "Satellite-dominated"
    if inv_segdup >= threshold:
        return "Inverted segmental duplication"
    if subfam >= threshold:
        return "Same-subfamily TE-dominated"
    if rep_l >= threshold and rep_r >= threshold:
        return "Composite repeat"
    if (rep_l >= threshold and rep_r < 0.20) or (rep_r >= threshold and rep_l < 0.20):
        return "Asymmetric repeat-associated"
    if rep_l < 0.20 and rep_r < 0.20:
        return "Repeat-poor"
    return "Other/unclassified"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--ir-tsv", type=Path, required=True)
    parser.add_argument("--rmsk-bed", type=Path, required=True)
    parser.add_argument("--censat-bed", type=Path, required=True)
    parser.add_argument("--sedef-blocks-bed", type=Path, required=True)
    parser.add_argument("--sedef-pairs-tsv", type=Path, required=True)
    parser.add_argument("--gene-body-bed", type=Path, required=True)
    parser.add_argument("--centromeres-tsv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    print(f"[compute_ir_substrate] {args.chrom}: loading IR table", flush=True)
    ir = pd.read_csv(args.ir_tsv, sep="\t")
    ir = ir[ir["chrom"].eq(args.chrom)].copy()
    ir = ir.reset_index(drop=True)
    ir["ir_id"] = [f"{args.chrom}:{i}:{raw}" for i, raw in enumerate(ir["raw_call_id"].astype(str))]
    print(f"[compute_ir_substrate] {args.chrom}: loaded {len(ir)} IR calls", flush=True)

    cent = pd.read_csv(args.centromeres_tsv, sep="\t").set_index("chrom")["centromere_position_bp"].to_dict()
    centromere = int(cent.get(args.chrom, -1))
    inverted_pairs = load_inverted_sedef_pairs(args.sedef_pairs_tsv, args.chrom)
    b1_index = build_pair_index(inverted_pairs)
    b2_index = build_pair_index([(b2, b1) for b1, b2 in inverted_pairs])
    print(f"[compute_ir_substrate] {args.chrom}: loaded {len(inverted_pairs)} same-chrom inverted SEDEF pairs", flush=True)

    with tempfile.TemporaryDirectory(prefix=f"{args.chrom}.ir_substrate.") as tmp:
        arms_bed = Path(tmp) / f"{args.chrom}.arms.bed"
        print(f"[compute_ir_substrate] {args.chrom}: writing arm BED", flush=True)
        write_arms_bed(ir, arms_bed)
        print(f"[compute_ir_substrate] {args.chrom}: intersecting RepeatMasker", flush=True)
        rmsk = collect_rmsk(arms_bed, args.rmsk_bed)
        print(f"[compute_ir_substrate] {args.chrom}: intersecting CenSat satellite annotation", flush=True)
        satellite = collect_simple_fraction(arms_bed, args.censat_bed)
        print(f"[compute_ir_substrate] {args.chrom}: intersecting SEDEF blocks", flush=True)
        segdup_any = collect_simple_fraction(arms_bed, args.sedef_blocks_bed)
        print(f"[compute_ir_substrate] {args.chrom}: intersecting gene bodies", flush=True)
        gene = collect_simple_fraction(arms_bed, args.gene_body_bed)

    print(f"[compute_ir_substrate] {args.chrom}: building per-IR summaries", flush=True)
    rows = []
    long_rows = []
    for row in ir.itertuples(index=False):
        ir_id = row.ir_id
        left = rmsk.get(ir_id, {}).get("L")
        right = rmsk.get(ir_id, {}).get("R")
        if left is None or right is None:
            continue
        left_interval = (int(row.left_start) - 1, int(row.left_end))
        right_interval = (int(row.right_start) - 1, int(row.right_end))
        inv_l, inv_r = inverted_segdup_fractions(left_interval, right_interval, b1_index, b2_index)
        best_family, best_family_frac = best_shared(left["te_family_fraction"], right["te_family_fraction"])
        best_subfamily, best_subfamily_frac = best_shared(left["te_subfamily_fraction"], right["te_subfamily_fraction"])
        out = {
            "ir_id": ir_id,
            "raw_call_id": row.raw_call_id,
            "chrom": row.chrom,
            "left_start": row.left_start,
            "left_end": row.left_end,
            "right_start": row.right_start,
            "right_end": row.right_end,
            "arm_len_left": row.arm_len_left,
            "arm_len_right": row.arm_len_right,
            "mean_arm_len": row.mean_arm_len,
            "spacer_len": row.spacer_len,
            "identity": row.identity,
            "indel_pct": row.indel_pct,
            "score": row.score,
            "distance_to_centromere_bp": abs(((left_interval[0] + right_interval[1]) // 2) - centromere) if centromere >= 0 else math.nan,
            "gene_body_fraction_L": gene.get(ir_id, {}).get("L", 0.0),
            "gene_body_fraction_R": gene.get(ir_id, {}).get("R", 0.0),
            "genic_intergenic_status": "genic" if max(gene.get(ir_id, {}).get("L", 0.0), gene.get(ir_id, {}).get("R", 0.0)) > 0 else "intergenic",
            "repeat_fraction_L": left["repeat_fraction"],
            "repeat_fraction_R": right["repeat_fraction"],
            "satellite_fraction_L": satellite.get(ir_id, {}).get("L", 0.0),
            "satellite_fraction_R": satellite.get(ir_id, {}).get("R", 0.0),
            "segdup_fraction_L": segdup_any.get(ir_id, {}).get("L", 0.0),
            "segdup_fraction_R": segdup_any.get(ir_id, {}).get("R", 0.0),
            "inverted_segdup_fraction_L": inv_l,
            "inverted_segdup_fraction_R": inv_r,
            "shared_class_score": shared_score(left["class_fraction"], right["class_fraction"]),
            "shared_family_score": shared_score(left["family_fraction"], right["family_fraction"]),
            "shared_subfamily_score": shared_score(left["subfamily_fraction"], right["subfamily_fraction"]),
            "best_shared_te_family": best_family,
            "best_shared_te_family_fraction": best_family_frac,
            "best_shared_te_subfamily": best_subfamily,
            "best_shared_te_subfamily_fraction": best_subfamily_frac,
            "satellite_supported": min(satellite.get(ir_id, {}).get("L", 0.0), satellite.get(ir_id, {}).get("R", 0.0)) >= 0.20,
            "satellite_dominated": min(satellite.get(ir_id, {}).get("L", 0.0), satellite.get(ir_id, {}).get("R", 0.0)) >= 0.50,
            "same_family_te_supported": bool(set(left["family_presence"]) & set(right["family_presence"])),
            "same_subfamily_te_supported": bool(set(left["subfamily_presence"]) & set(right["subfamily_presence"])),
            "opposite_orientation_te_pair": opposite_strand_pair(left["subfamily_presence"], right["subfamily_presence"])
            or opposite_strand_pair(left["family_presence"], right["family_presence"]),
            "inverted_segdup_supported": min(inv_l, inv_r) >= 0.20,
            "repeat_poor": left["repeat_fraction"] < 0.20 and right["repeat_fraction"] < 0.20,
            "asymmetric": (left["repeat_fraction"] >= 0.50 and right["repeat_fraction"] < 0.20)
            or (right["repeat_fraction"] >= 0.50 and left["repeat_fraction"] < 0.20),
        }
        for threshold in PRIMARY_THRESHOLDS:
            out[f"primary_class_t{int(threshold * 100)}"] = primary_class(out, threshold)
        rows.append(out)

        for system, left_map, right_map in [
            ("repeat_class", left["class_fraction"], right["class_fraction"]),
            ("repeat_family", left["family_fraction"], right["family_fraction"]),
            ("repeat_subfamily", left["subfamily_fraction"], right["subfamily_fraction"]),
        ]:
            for label in sorted(set(left_map) | set(right_map)):
                long_rows.append(
                    {
                        "ir_id": ir_id,
                        "chrom": row.chrom,
                        "system": system,
                        "label": label,
                        "fraction_L": left_map.get(label, 0.0),
                        "fraction_R": right_map.get(label, 0.0),
                        "shared_min_fraction": min(left_map.get(label, 0.0), right_map.get(label, 0.0)),
                    }
                )

    print(f"[compute_ir_substrate] {args.chrom}: writing {len(rows)} summary rows and {len(long_rows)} composition rows", flush=True)
    pd.DataFrame(rows).to_csv(
        args.out_dir / f"{args.chrom}.ir_substrate_summary.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    pd.DataFrame(long_rows).to_csv(
        args.out_dir / f"{args.chrom}.ir_substrate_composition_long.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
