#!/usr/bin/env python3
"""Disk-sort based compact DW-IRF filtering for very large coordinate tables."""
from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import statistics as stats
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

csv.field_size_limit(sys.maxsize)

FIELDS = [
    "raw_call_id", "D", "W", "interval_size", "chrom", "left_start", "left_end",
    "right_start", "right_end", "arm_len_left", "arm_len_right", "min_arm_len",
    "mean_arm_len", "spacer_len", "identity", "indel_pct", "score", "orientation",
    "source_run", "source_line_id",
]
TOTAL_FIELD = "total_arm_len"
IDX_FIELD = "input_index"
TMP_FIELDS = FIELDS + [TOTAL_FIELD, IDX_FIELD]


@dataclass
class Kept:
    row: list[str]
    call_id: str
    orient: str
    ls: int
    le: int
    rs: int
    re: int


def as_int(x: str, default: int = 0) -> int:
    try:
        if x in ("", "NA"):
            return default
        return int(float(x))
    except Exception:
        return default


def as_float(x: str, default: float = 0.0) -> float:
    try:
        if x in ("", "NA"):
            return default
        return float(x)
    except Exception:
        return default


def run_sort(input_path: Path, output_path: Path, keys: list[str], tmp_dir: Path, memory: str) -> None:
    cmd = ["sort", "-T", str(tmp_dir), "-S", memory, "-t", "\t", *keys, str(input_path)]
    with output_path.open("w") as out:
        subprocess.run(cmd, stdout=out, check=True)


def build_rank_table(input_path: Path, tmp_path: Path) -> int:
    count = 0
    with input_path.open(newline="") as ih, tmp_path.open("w", newline="") as oh:
        reader = csv.DictReader(ih, delimiter="\t")
        writer = csv.writer(oh, delimiter="\t", lineterminator="\n")
        for idx, row in enumerate(reader, 1):
            vals = [row.get(f, row.get("raw_line_id", "")) if f == "source_line_id" else row.get(f, "") for f in FIELDS]
            ls = as_int(row.get("left_start", "0"))
            le = as_int(row.get("left_end", "0"))
            rs = as_int(row.get("right_start", "0"))
            re = as_int(row.get("right_end", "0"))
            total_len = max(0, le - ls) + max(0, re - rs)
            writer.writerow(vals + [str(total_len), str(idx)])
            count += 1
    return count


def run_dirs(runs_root: Path) -> list[Path]:
    return sorted([p for p in runs_root.iterdir() if p.is_dir() and p.name.startswith("D")]) if runs_root.exists() else []


def combine_compact_runs(runs_root: Path, out_path: Path, min_arm_len: int) -> tuple[int, int, int]:
    """Combine per-D compact parsed_calls.tsv files without raw output lines."""
    total = kept = missing = 0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as oh:
        writer = csv.DictWriter(oh, delimiter="\t", fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        for rd in run_dirs(runs_root):
            parsed = rd / "parsed_calls.tsv"
            if not parsed.exists():
                missing += 1
                continue
            with parsed.open(newline="") as ih:
                reader = csv.DictReader(ih, delimiter="\t")
                forbidden = {"raw_line", "raw_source_file", "sequence", "left_sequence", "right_sequence", "ir_sequence"}
                if reader.fieldnames and forbidden.intersection({h.lower() for h in reader.fieldnames}):
                    raise RuntimeError(f"{parsed} contains sequence/raw-line columns; refusing compact collection")
                for row in reader:
                    total += 1
                    if as_int(row.get("min_arm_len", "0")) < min_arm_len:
                        continue
                    writer.writerow({field: row.get(field, row.get("raw_line_id", "")) if field == "source_line_id" else row.get(field, "") for field in FIELDS})
                    kept += 1
    return total, kept, missing


def exact_dedup(sorted_by_key: Path, dedup_tmp: Path, dedup_tsv: Path) -> tuple[int, int]:
    seen = 0
    kept = 0
    prev_key = None
    with sorted_by_key.open(newline="") as ih, dedup_tmp.open("w", newline="") as tmp, dedup_tsv.open("w", newline="") as out:
        reader = csv.reader(ih, delimiter="\t")
        tmp_writer = csv.writer(tmp, delimiter="\t", lineterminator="\n")
        out_writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        out_writer.writerow(FIELDS)
        for row in reader:
            seen += 1
            key = (row[17], row[5], row[6], row[7], row[8])
            if key == prev_key:
                continue
            prev_key = key
            kept += 1
            tmp_writer.writerow(row)
            out_writer.writerow(row[: len(FIELDS)])
    return seen, kept


def contained(row: list[str], candidate: Kept, tol: int) -> bool:
    orient = row[17] or "+/-"
    ls = as_int(row[5]); le = as_int(row[6]); rs = as_int(row[7]); re = as_int(row[8])
    return (
        orient == candidate.orient
        and ls >= candidate.ls - tol
        and le <= candidate.le + tol
        and rs >= candidate.rs - tol
        and re <= candidate.re + tol
    )


def stream_containment_legacy(
    sorted_by_rank: Path,
    kept_tsv: Path,
    removed_tsv: Path,
    bin_size: int,
    tolerance: int,
    max_summary_rows: int,
) -> tuple[int, int, list[list[str]]]:
    checked = kept_count = removed_count = 0
    index: dict[tuple[str, int], list[Kept]] = {}
    kept_for_summary: list[list[str]] = []
    t0 = time.time()
    with sorted_by_rank.open(newline="") as ih, kept_tsv.open("w", newline="") as kh, removed_tsv.open("w", newline="") as rh:
        reader = csv.reader(ih, delimiter="\t")
        kept_writer = csv.writer(kh, delimiter="\t", lineterminator="\n")
        removed_writer = csv.writer(rh, delimiter="\t", lineterminator="\n")
        kept_writer.writerow(FIELDS + ["contained_filter_status"])
        removed_writer.writerow(FIELDS + ["removed_reason", "contained_in_call_id"])
        for row in reader:
            checked += 1
            orient = row[17] or "+/-"
            ls = as_int(row[5]); le = as_int(row[6]); rs = as_int(row[7]); re = as_int(row[8])
            b0 = ls // bin_size
            container = None
            for candidate in index.get((orient, b0), []):
                if contained(row, candidate, tolerance):
                    container = candidate
                    break
            if container is None:
                kept_count += 1
                kept_writer.writerow(row[: len(FIELDS)] + ["kept"])
                if max_summary_rows <= 0 or len(kept_for_summary) < max_summary_rows:
                    kept_for_summary.append(row[: len(FIELDS)])
                kept_obj = Kept(row, row[0], orient, ls, le, rs, re)
                for b in range(ls // bin_size, le // bin_size + 1):
                    index.setdefault((orient, b), []).append(kept_obj)
            else:
                removed_count += 1
                removed_writer.writerow(row[: len(FIELDS)] + ["both_arms_contained_in_better_or_equal_call", container.call_id])
            if checked % 100000 == 0:
                print(f"containment_progress\tchecked={checked}\tkept={kept_count}\tremoved={removed_count}\telapsed={time.time()-t0:.1f}", flush=True)
    return kept_count, removed_count, kept_for_summary


class RTreeContainmentIndex:
    """Exact dynamic four-dimensional dominance index.

    A retained call B contains query call A when, for the same orientation,
    B.ls <= A.ls + tol, B.le >= A.le - tol, B.rs <= A.rs + tol, and
    B.re >= A.re - tol. Negating the two end coordinates turns all four
    predicates into upper-bound point queries supported by SQLite rtree_i32.
    """

    def __init__(self) -> None:
        self.conn = sqlite3.connect(":memory:")
        self.conn.execute("PRAGMA journal_mode=OFF")
        self.conn.execute("PRAGMA synchronous=OFF")
        self.conn.execute("PRAGMA temp_store=MEMORY")
        self.tables: dict[str, str] = {}
        self.call_ids: dict[int, str] = {}
        self.next_id = 1

    def _table(self, orientation: str) -> str:
        table = self.tables.get(orientation)
        if table is not None:
            return table
        table = f"containment_{len(self.tables)}"
        self.conn.execute(
            f"CREATE VIRTUAL TABLE {table} USING rtree_i32("
            "id, ls_min, ls_max, neg_le_min, neg_le_max, "
            "rs_min, rs_max, neg_re_min, neg_re_max)"
        )
        self.tables[orientation] = table
        return table

    def find_container(
        self,
        orientation: str,
        ls: int,
        le: int,
        rs: int,
        re: int,
        tolerance: int,
    ) -> str | None:
        table = self.tables.get(orientation)
        if table is None:
            return None
        row = self.conn.execute(
            f"SELECT id FROM {table} "
            "WHERE ls_min <= ? AND neg_le_min <= ? "
            "AND rs_min <= ? AND neg_re_min <= ? LIMIT 1",
            (ls + tolerance, -le + tolerance, rs + tolerance, -re + tolerance),
        ).fetchone()
        return None if row is None else self.call_ids[int(row[0])]

    def add(self, call_id: str, orientation: str, ls: int, le: int, rs: int, re: int) -> None:
        table = self._table(orientation)
        idx = self.next_id
        self.next_id += 1
        self.call_ids[idx] = call_id
        self.conn.execute(
            f"INSERT INTO {table} VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (idx, ls, ls, -le, -le, rs, rs, -re, -re),
        )

    def close(self) -> None:
        self.conn.close()


def stream_containment_rtree(
    sorted_by_rank: Path,
    kept_tsv: Path,
    removed_tsv: Path,
    tolerance: int,
    max_summary_rows: int,
) -> tuple[int, int, list[list[str]]]:
    checked = kept_count = removed_count = 0
    kept_for_summary: list[list[str]] = []
    index = RTreeContainmentIndex()
    t0 = time.time()
    try:
        with sorted_by_rank.open(newline="") as ih, kept_tsv.open("w", newline="") as kh, removed_tsv.open("w", newline="") as rh:
            reader = csv.reader(ih, delimiter="\t")
            kept_writer = csv.writer(kh, delimiter="\t", lineterminator="\n")
            removed_writer = csv.writer(rh, delimiter="\t", lineterminator="\n")
            kept_writer.writerow(FIELDS + ["contained_filter_status"])
            removed_writer.writerow(FIELDS + ["removed_reason", "contained_in_call_id"])
            for row in reader:
                checked += 1
                call_id = row[0]
                orient = row[17] or "+/-"
                ls = as_int(row[5]); le = as_int(row[6]); rs = as_int(row[7]); re = as_int(row[8])
                container_id = index.find_container(orient, ls, le, rs, re, tolerance)
                if container_id is None:
                    kept_count += 1
                    kept_writer.writerow(row[: len(FIELDS)] + ["kept"])
                    if max_summary_rows <= 0 or len(kept_for_summary) < max_summary_rows:
                        kept_for_summary.append(row[: len(FIELDS)])
                    index.add(call_id, orient, ls, le, rs, re)
                else:
                    removed_count += 1
                    removed_writer.writerow(
                        row[: len(FIELDS)]
                        + ["both_arms_contained_in_better_or_equal_call", container_id]
                    )
                if checked % 100000 == 0:
                    print(
                        f"containment_progress\tengine=rtree\tchecked={checked}"
                        f"\tkept={kept_count}\tremoved={removed_count}"
                        f"\telapsed={time.time()-t0:.1f}",
                        flush=True,
                    )
    finally:
        index.close()
    return kept_count, removed_count, kept_for_summary


def stream_containment(
    sorted_by_rank: Path,
    kept_tsv: Path,
    removed_tsv: Path,
    bin_size: int,
    tolerance: int,
    max_summary_rows: int,
    engine: str,
) -> tuple[int, int, list[list[str]]]:
    if engine == "legacy-bin":
        return stream_containment_legacy(
            sorted_by_rank,
            kept_tsv,
            removed_tsv,
            bin_size,
            tolerance,
            max_summary_rows,
        )
    if engine == "rtree":
        return stream_containment_rtree(
            sorted_by_rank,
            kept_tsv,
            removed_tsv,
            tolerance,
            max_summary_rows,
        )
    raise ValueError(f"unknown containment engine: {engine}")


def write_frequency_table(path: Path, values: list[float], bins: list[float], label: str) -> None:
    with path.open("w", newline="") as oh:
        writer = csv.writer(oh, delimiter="\t", lineterminator="\n")
        writer.writerow([f"{label}_bin_start", f"{label}_bin_end", "count"])
        for lo, hi in zip(bins[:-1], bins[1:]):
            writer.writerow([int(lo), int(hi), sum(lo <= v < hi for v in values)])
        writer.writerow([int(bins[-1]), "inf", sum(v >= bins[-1] for v in values)])


def make_plots(out_dir: Path, rows: list[list[str]], long_threshold: int) -> None:
    plots = out_dir / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    arms = [as_float(r[12]) for r in rows]
    spacers = [as_int(r[13]) for r in rows]
    if not arms:
        return
    arm_bins = [1000, 2000, 5000, 10000, 50000, 100000, 250000, 500000, 1000000]
    spacer_bins = [0, 10000, 100000, 1000000, 5000000, 10000000, 20000000, 40000000, 80000000]
    write_frequency_table(out_dir / "tables" / "mean_arm_length_frequency_table.tsv", arms, arm_bins, "mean_arm_length")
    write_frequency_table(out_dir / "tables" / "spacer_length_frequency_table.tsv", spacers, spacer_bins, "spacer_length")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        (plots / "PLOTS_NOT_CREATED.txt").write_text(f"matplotlib unavailable: {exc}\n")
        return
    plt.figure(figsize=(9, 5))
    plt.hist(arms, bins=arm_bins + [max(max(arms), arm_bins[-1]) + 1], log=True, edgecolor="black")
    plt.xscale("log"); plt.xlabel("Mean arm length (bp)"); plt.ylabel("IR count (log)")
    plt.title("Contained-filtered DW-IRF calls: arm length"); plt.tight_layout()
    plt.savefig(plots / "mean_arm_length_frequency.png", dpi=180); plt.close()
    plt.figure(figsize=(9, 5))
    plt.hist(spacers, bins=spacer_bins + [max(max(spacers), spacer_bins[-1]) + 1], log=True, edgecolor="black")
    plt.xscale("symlog", linthresh=10000); plt.xlabel("Spacer length (bp)"); plt.ylabel("IR count (log)")
    plt.title("Contained-filtered DW-IRF calls: spacer length"); plt.tight_layout()
    plt.savefig(plots / "spacer_length_frequency.png", dpi=180); plt.close()
    step = max(1, len(rows) // 250000)
    sample = rows[::step]
    plt.figure(figsize=(7, 6))
    plt.scatter([as_int(r[13]) for r in sample], [as_float(r[12]) for r in sample], s=2, alpha=0.35)
    plt.xscale("symlog", linthresh=10000); plt.yscale("log")
    plt.xlabel("Spacer length (bp)"); plt.ylabel("Mean arm length (bp)")
    plt.title("Spacer vs arm length"); plt.tight_layout()
    plt.savefig(plots / "spacer_vs_mean_arm_length_dotplot.png", dpi=180); plt.close()
    long_rows = [r for r in rows if as_float(r[12]) >= long_threshold]
    if long_rows:
        chrom_len = max(max(as_int(r[6]), as_int(r[8])) for r in long_rows)
        fig_h = max(5, min(18, 0.22 * len(long_rows) + 2))
        plt.figure(figsize=(14, fig_h))
        for y, r in enumerate(sorted(long_rows, key=lambda x: (as_int(x[5]), as_int(x[7])))):
            plt.plot([as_int(r[5]), as_int(r[6])], [y, y], lw=4, color="#2c7fb8")
            plt.plot([as_int(r[7]), as_int(r[8])], [y, y], lw=4, color="#f03b20")
            plt.plot([(as_int(r[5]) + as_int(r[6])) / 2, (as_int(r[7]) + as_int(r[8])) / 2], [y, y], lw=0.7, color="0.55", alpha=0.6)
        plt.xlim(0, chrom_len * 1.02); plt.yticks([])
        plt.xlabel("chrY coordinate (bp)")
        plt.title(f"DW-IRF calls with mean arm length >= {long_threshold:,} bp")
        plt.tight_layout(); plt.savefig(plots / f"chry_ir_positions_mean_arm_ge{long_threshold}.png", dpi=180); plt.close()


def summarize(vals: list[float]) -> dict[str, float | None]:
    return {"min": min(vals), "median": stats.median(vals), "max": max(vals)} if vals else {"min": None, "median": None, "max": None}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", type=Path, help="Existing compact arm-filtered TSV")
    source.add_argument("--runs-root", type=Path, help="Directory containing per-D run directories with compact parsed_calls.tsv")
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--d-values", type=Path, help="Requested D value file for summary/validation accounting")
    parser.add_argument("--min-arm-len", type=int, default=1000)
    parser.add_argument("--sort-memory", default="4G")
    parser.add_argument("--containment-bin-size", type=int, default=100000)
    parser.add_argument("--containment-tolerance-bp", type=int, default=0)
    parser.add_argument(
        "--containment-engine",
        choices=("rtree", "legacy-bin"),
        default="rtree",
        help="Exact containment query implementation; legacy-bin is retained for validation",
    )
    parser.add_argument("--long-arm-threshold", type=int, default=250000)
    parser.add_argument("--max-summary-rows", type=int, default=500000, help="Maximum kept calls held in memory for plots/sample summaries; 0 means unlimited")
    args = parser.parse_args()
    start = time.time()
    tables = args.out_dir / "tables"; tmp = args.out_dir / "tmp"
    tables.mkdir(parents=True, exist_ok=True); tmp.mkdir(parents=True, exist_ok=True)
    compact_input = args.input
    raw_call_count = None
    missing_parsed_runs = 0
    if args.runs_root is not None:
        compact_input = tables / f"all_arm{args.min_arm_len}_calls_compact.tsv"
        raw_call_count, n_arm, missing_parsed_runs = combine_compact_runs(args.runs_root, compact_input, args.min_arm_len)
        print(f"combined_compact_runs\traw_calls={raw_call_count}\tarm_ge_{args.min_arm_len}={n_arm}\tmissing_parsed_runs={missing_parsed_runs}", flush=True)
    assert compact_input is not None
    ranked = tmp / "rank_table.noheader.tsv"
    sorted_key = tmp / "sorted_by_key.noheader.tsv"
    dedup_tmp = tmp / "dedup.noheader.tsv"
    sorted_rank = tmp / "sorted_by_rank.noheader.tsv"
    n_input = build_rank_table(compact_input, ranked)
    run_sort(ranked, sorted_key, ["-k18,18", "-k6,6n", "-k7,7n", "-k8,8n", "-k9,9n", "-k12,12nr", "-k17,17nr", "-k21,21nr", "-k22,22n"], tmp, args.sort_memory)
    dedup_path = tables / f"all_arm{args.min_arm_len}_exact_dedup_compact.tsv"
    _, n_dedup = exact_dedup(sorted_key, dedup_tmp, dedup_path)
    run_sort(dedup_tmp, sorted_rank, ["-k12,12nr", "-k17,17nr", "-k21,21nr", "-k22,22n"], tmp, args.sort_memory)
    kept_path = tables / f"all_arm{args.min_arm_len}_contained_filtered_compact.tsv"
    removed_path = tables / "contained_removed_calls_compact.tsv"
    n_kept, n_removed, kept_rows = stream_containment(
        sorted_rank,
        kept_path,
        removed_path,
        args.containment_bin_size,
        args.containment_tolerance_bp,
        args.max_summary_rows,
        args.containment_engine,
    )
    make_plots(args.out_dir, kept_rows, args.long_arm_threshold)
    d_count = None
    if args.d_values and args.d_values.exists():
        d_count = sum(1 for line in args.d_values.read_text().splitlines() if line.strip() and not line.startswith("#"))
    successful_runs = failed_runs = None
    if args.runs_root is not None:
        successful_runs = failed_runs = 0
        for rd in run_dirs(args.runs_root):
            meta_path = rd / "run_metadata.json"
            try:
                meta = json.loads(meta_path.read_text())
            except Exception:
                meta = {}
            if meta.get("exit_code") == 0:
                successful_runs += 1
            else:
                failed_runs += 1
    summary = {
        "d_values": d_count,
        "successful_runs": successful_runs,
        "failed_runs": failed_runs,
        "raw_call_count": raw_call_count,
        f"input_arm_ge_{args.min_arm_len}_calls": n_input,
        "exact_dedup_calls": n_dedup,
        "exact_duplicates_removed": n_input - n_dedup,
        "contained_filtered_final_count": n_kept,
        "contained_removed_calls": n_removed,
        "containment_engine": args.containment_engine,
        "missing_parsed_runs": missing_parsed_runs,
        "summary_rows_retained_in_memory": len(kept_rows),
        "summary_rows_are_sample_limited": bool(args.max_summary_rows > 0 and n_kept > len(kept_rows)),
        "no_overlap_union_clustering_used": True,
        "containment_definition": "remove A only if both left and right arms are contained in a better/equal same-orientation call",
        "compact_coordinate_only": True,
        "raw_sequences_retained": False,
        "arm_length_summary": summarize([as_float(r[12]) for r in kept_rows]),
        "spacer_length_summary": summarize([as_int(r[13]) for r in kept_rows]),
        "identity_summary": summarize([as_float(r[14]) for r in kept_rows]),
        "elapsed_seconds": time.time() - start,
        "outputs": {"kept": str(kept_path), "removed": str(removed_path), "dedup": str(dedup_path)},
    }
    (args.out_dir / "compact_filter_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (args.out_dir / "compact_filter_summary.md").write_text("\n".join(["# Compact DW-IRF Direct Streaming Analysis", "", *[f"- {k}: {v}" for k, v in summary.items()]]) + "\n")
    (args.out_dir / "sweep_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (args.out_dir / "sweep_summary.md").write_text("\n".join(["# DW-IRF Sweep Summary", "", "Final redundancy handling: contained-call removal only. No overlap-union IRs are created.", "Outputs are coordinate-only; full IR sequences are not retained.", "", *[f"- {k}: {v}" for k, v in summary.items()]]) + "\n")
    print("summary\t" + json.dumps(summary, sort_keys=True), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
