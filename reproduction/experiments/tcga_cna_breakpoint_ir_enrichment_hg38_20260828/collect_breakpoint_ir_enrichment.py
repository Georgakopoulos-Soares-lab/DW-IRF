#!/usr/bin/env python3
"""Collect per-chromosome CNA breakpoint/IR enrichment outputs."""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
NULL_MODELS = ["circular_shift_null", "ir_pairing_null"]


def read_tsv(path: Path):
    with path.open(newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def parse_iteration(row: dict[str, str]) -> int | None:
    try:
        return int(row["iteration"])
    except Exception:
        return None


def include_model_iteration(model: str | None, iteration: int | None, max_pairing_iterations: int = 0) -> bool:
    if model is None or iteration is None:
        return False
    if model == "ir_pairing_null" and max_pairing_iterations > 0 and iteration > max_pairing_iterations:
        return False
    return True


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = []
        seen = set()
        for row in rows:
            for key in row:
                if key not in seen:
                    fieldnames.append(key)
                    seen.add(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def quantile(values: list[float], q: float) -> float:
    vals = sorted(values)
    if not vals:
        return math.nan
    pos = q * (len(vals) - 1)
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return vals[lo]
    frac = pos - lo
    return vals[lo] * (1 - frac) + vals[hi] * frac


def summarize_null(obs: float, null_values: list[float], tail: str = "upper") -> dict[str, object]:
    vals = [x for x in null_values if x == x]
    if not vals or obs != obs:
        return {
            "null_mean": math.nan,
            "null_median": math.nan,
            "null_p2_5": math.nan,
            "null_p97_5": math.nan,
            "observed_to_expected_ratio": math.nan,
            "p_empirical": math.nan,
        }
    mean = sum(vals) / len(vals)
    if tail == "lower":
        p = (1 + sum(1 for x in vals if x <= obs)) / (len(vals) + 1)
    else:
        p = (1 + sum(1 for x in vals if x >= obs)) / (len(vals) + 1)
    return {
        "null_mean": mean,
        "null_median": quantile(vals, 0.5),
        "null_p2_5": quantile(vals, 0.025),
        "null_p97_5": quantile(vals, 0.975),
        "observed_to_expected_ratio": (obs / mean) if mean else math.nan,
        "p_empirical": p,
    }


def percent(value: float) -> float:
    return value * 100.0 if value == value else math.nan


def add_fraction_percent_columns(row: dict[str, object]) -> dict[str, object]:
    for key in ["observed_fraction", "null_mean", "null_median", "null_p2_5", "null_p97_5"]:
        if key in row:
            row[key.replace("fraction", "percent") if key == "observed_fraction" else f"{key}_percent"] = percent(float(row[key]))
    return row


def add_homology_percent_columns(row: dict[str, object]) -> dict[str, object]:
    if str(row.get("metric", "")).startswith("fraction_"):
        for key in ["observed_value", "null_mean", "null_median", "null_p2_5", "null_p97_5"]:
            if key in row:
                out_key = "observed_percent" if key == "observed_value" else f"{key}_percent"
                row[out_key] = percent(float(row[key]))
    return row


def median_from_hist(hist: dict[int, int]) -> float:
    total = sum(hist.values())
    if total <= 0:
        return math.nan
    target = (total + 1) / 2
    running = 0
    for b in range(100):
        running += hist.get(b, 0)
        if running >= target:
            return (b + 0.5) / 100.0
    return 0.995


def breakpoint_count_paths(exp_dir: Path, pairing_source_dir: Path | None, chrom: str) -> list[tuple[Path, bool]]:
    paths = [(exp_dir / "results" / "by_chrom" / f"{chrom}.breakpoint_counts.tsv", pairing_source_dir is not None)]
    if pairing_source_dir is not None:
        paths.append((pairing_source_dir / "results" / "by_chrom" / f"{chrom}.breakpoint_counts.tsv", False))
    return paths


def homology_paths(exp_dir: Path, pairing_source_dir: Path | None, chrom: str, filename: str) -> list[tuple[Path, bool]]:
    paths = [(exp_dir / "results" / "by_chrom" / f"{chrom}.{filename}", pairing_source_dir is not None)]
    if pairing_source_dir is not None:
        paths.append((pairing_source_dir / "results" / "by_chrom" / f"{chrom}.{filename}", False))
    return paths


def collect_counts(exp_dir: Path, chroms: list[str], max_pairing_iterations: int = 0, pairing_source_dir: Path | None = None):
    counts = defaultdict(lambda: [0, 0])
    for chrom in chroms:
        for path, skip_pairing in breakpoint_count_paths(exp_dir, pairing_source_dir, chrom):
            for row in read_tsv(path):
                if skip_pairing and row.get("model") == "ir_pairing_null":
                    continue
                if pairing_source_dir is not None and not skip_pairing and row.get("model") != "ir_pairing_null":
                    continue
                iteration = parse_iteration(row)
                if not include_model_iteration(row.get("model"), iteration, max_pairing_iterations):
                    continue
                try:
                    event_count = int(row["event_count"])
                    total_count = int(row["total_cna_count"])
                except Exception:
                    continue
                key = (
                    row["model"],
                    iteration,
                    row["cna_type"],
                    row["length_stratum"],
                    row["metric"],
                )
                counts[key][0] += event_count
                counts[key][1] += total_count
    return counts


def collect_counts_by_chrom(exp_dir: Path, chroms: list[str], max_pairing_iterations: int = 0, pairing_source_dir: Path | None = None):
    return {chrom: collect_counts(exp_dir, [chrom], max_pairing_iterations, pairing_source_dir) for chrom in chroms}


def make_metric_rows(counts, metrics: list[str], null_models: list[str]) -> list[dict[str, object]]:
    rows = []
    keys = sorted(k for k in counts if k[0] == "observed" and k[4] in metrics)
    for _model, _it, cna_type, length_stratum, metric in keys:
        obs_count, obs_total = counts[("observed", 0, cna_type, length_stratum, metric)]
        obs = obs_count / obs_total if obs_total else math.nan
        for null_model in null_models:
            null_values = []
            null_counts = []
            iterations = sorted(k[1] for k in counts if k[0] == null_model and k[2:] == (cna_type, length_stratum, metric))
            if not iterations:
                continue
            for iteration in iterations:
                n, total = counts[(null_model, iteration, cna_type, length_stratum, metric)]
                null_counts.append(n)
                null_values.append(n / total if total else math.nan)
            summary = summarize_null(obs, null_values, "upper")
            row = {
                    "null_model": null_model,
                    "cna_type": cna_type,
                    "length_stratum": length_stratum,
                    "metric": metric,
                    "observed_event_count": obs_count,
                    "observed_total_cna_count": obs_total,
                    "observed_fraction": obs,
                    "mean_null_count": sum(null_counts) / len(null_counts) if null_counts else math.nan,
                    **summary,
                    "null_iterations": len(null_values),
                }
            rows.append(add_fraction_percent_columns(row))
    return rows


def add_chrom(rows: list[dict[str, object]], chrom: str) -> list[dict[str, object]]:
    return [{"chrom": chrom, **row} for row in rows]


def collect_homology(exp_dir: Path, chroms: list[str], max_pairing_iterations: int = 0, pairing_source_dir: Path | None = None):
    stats = defaultdict(lambda: [0, 0, 0, 0])
    hist = defaultdict(lambda: defaultdict(int))
    for chrom in chroms:
        for stats_path, skip_pairing in homology_paths(exp_dir, pairing_source_dir, chrom, "homologous_offset_stats.tsv"):
          for row in read_tsv(stats_path):
            if skip_pairing and row.get("model") == "ir_pairing_null":
                continue
            if pairing_source_dir is not None and not skip_pairing and row.get("model") != "ir_pairing_null":
                continue
            iteration = parse_iteration(row)
            if not include_model_iteration(row.get("model"), iteration, max_pairing_iterations):
                continue
            try:
                n = int(row["paired_cna_count"])
                c05 = int(row["d_le_005_count"])
                c10 = int(row["d_le_010_count"])
                c20 = int(row["d_le_020_count"])
            except Exception:
                continue
            key = (row["model"], iteration, row["cna_type"], row["length_stratum"])
            stats[key][0] += n
            stats[key][1] += c05
            stats[key][2] += c10
            stats[key][3] += c20
        for hist_path, skip_pairing in homology_paths(exp_dir, pairing_source_dir, chrom, "homologous_offset_hist.tsv"):
          for row in read_tsv(hist_path):
            if skip_pairing and row.get("model") == "ir_pairing_null":
                continue
            if pairing_source_dir is not None and not skip_pairing and row.get("model") != "ir_pairing_null":
                continue
            iteration = parse_iteration(row)
            if not include_model_iteration(row.get("model"), iteration, max_pairing_iterations):
                continue
            try:
                bin_i = int(round(float(row["d_bin_start"]) * 100))
                count = int(row["count"])
            except Exception:
                continue
            key = (row["model"], iteration, row["cna_type"], row["length_stratum"])
            hist[key][bin_i] += count
    return stats, hist


def collect_homology_by_chrom(exp_dir: Path, chroms: list[str], max_pairing_iterations: int = 0, pairing_source_dir: Path | None = None):
    return {chrom: collect_homology(exp_dir, [chrom], max_pairing_iterations, pairing_source_dir) for chrom in chroms}


def make_homology_rows(stats, hist) -> list[dict[str, object]]:
    rows = []
    observed_keys = sorted(k for k in stats if k[0] == "observed")
    for _model, _iteration, cna_type, length_stratum in observed_keys:
        obs_key = ("observed", 0, cna_type, length_stratum)
        obs_n, obs_05, obs_10, obs_20 = stats[obs_key]
        obs_median = median_from_hist(hist[obs_key])
        obs_f05 = obs_05 / obs_n if obs_n else math.nan
        obs_f10 = obs_10 / obs_n if obs_n else math.nan
        obs_f20 = obs_20 / obs_n if obs_n else math.nan
        for null_model in NULL_MODELS:
            iterations = sorted(k[1] for k in stats if k[0] == null_model and k[2:] == (cna_type, length_stratum))
            if not iterations:
                continue
            null_n = []
            null_median = []
            null_f05 = []
            null_f10 = []
            null_f20 = []
            for iteration in iterations:
                key = (null_model, iteration, cna_type, length_stratum)
                n, c05, c10, c20 = stats[key]
                null_n.append(n)
                null_median.append(median_from_hist(hist[key]))
                null_f05.append(c05 / n if n else math.nan)
                null_f10.append(c10 / n if n else math.nan)
                null_f20.append(c20 / n if n else math.nan)
            for metric, obs, values, tail in [
                ("median_d_homology", obs_median, null_median, "lower"),
                ("fraction_d_le_0.05", obs_f05, null_f05, "upper"),
                ("fraction_d_le_0.10", obs_f10, null_f10, "upper"),
                ("fraction_d_le_0.20", obs_f20, null_f20, "upper"),
            ]:
                row = {
                        "null_model": null_model,
                        "cna_type": cna_type,
                        "length_stratum": length_stratum,
                        "metric": metric,
                        "observed_paired_cna_count": obs_n,
                        "observed_value": obs,
                        "mean_null_paired_cna_count": sum(null_n) / len(null_n) if null_n else math.nan,
                        **summarize_null(obs, values, tail),
                        "null_iterations": len(values),
                    }
                rows.append(add_homology_percent_columns(row))
    return rows


def make_homology_distribution_rows(hist) -> list[dict[str, object]]:
    raw = defaultdict(float)
    iter_seen = defaultdict(set)
    for (model, iteration, cna_type, length_stratum), bins in hist.items():
        if cna_type != "all" or length_stratum != "all_lengths":
            continue
        iter_seen[model].add(iteration)
        for bin_i, count in bins.items():
            raw[(model, bin_i)] += count
    totals = defaultdict(float)
    for (model, _bin_i), count in raw.items():
        divisor = len(iter_seen[model]) if model != "observed" and iter_seen[model] else 1
        totals[model] += count / divisor
    rows = []
    for (model, bin_i), count in sorted(raw.items()):
        divisor = len(iter_seen[model]) if model != "observed" and iter_seen[model] else 1
        value = count / divisor
        total = totals[model]
        rows.append(
            {
                "model": model,
                "d_bin_start": bin_i / 100.0,
                "d_bin_end": (bin_i + 1) / 100.0,
                "count_total_or_mean_null": value,
                "fraction": value / total if total else math.nan,
                "percent": percent(value / total) if total else math.nan,
                "iterations": len(iter_seen[model]),
            }
        )
    return rows


def collect_boundary(exp_dir: Path, chroms: list[str]):
    counts = defaultdict(lambda: [0, 0])
    for chrom in chroms:
        path = exp_dir / "results" / "by_chrom" / f"{chrom}.boundary_distance_counts.tsv"
        for row in read_tsv(path):
            iteration = parse_iteration(row)
            if not include_model_iteration(row.get("model"), iteration):
                continue
            try:
                breakpoint_count = int(row["breakpoint_count"])
                total_breakpoints = int(row["total_breakpoints"])
            except Exception:
                continue
            key = (
                row["model"],
                iteration,
                row["cna_type"],
                row["length_stratum"],
                row["boundary_type"],
                row["distance_bin"],
            )
            counts[key][0] += breakpoint_count
            counts[key][1] += total_breakpoints
    rows = []
    for _model, _it, cna_type, length_stratum, boundary_type, distance_bin in sorted(k for k in counts if k[0] == "observed"):
        obs_count, obs_total = counts[("observed", 0, cna_type, length_stratum, boundary_type, distance_bin)]
        obs = obs_count / obs_total if obs_total else math.nan
        iterations = sorted(k[1] for k in counts if k[0] == "circular_shift_null" and k[2:] == (cna_type, length_stratum, boundary_type, distance_bin))
        values = []
        null_counts = []
        for iteration in iterations:
            n, total = counts[("circular_shift_null", iteration, cna_type, length_stratum, boundary_type, distance_bin)]
            null_counts.append(n)
            values.append(n / total if total else math.nan)
        row = {
                "null_model": "circular_shift_null",
                "cna_type": cna_type,
                "length_stratum": length_stratum,
                "boundary_type": boundary_type,
                "distance_bin": distance_bin,
                "observed_breakpoint_count": obs_count,
                "observed_total_breakpoints": obs_total,
                "observed_fraction": obs,
                "mean_null_count": sum(null_counts) / len(null_counts) if null_counts else math.nan,
                **summarize_null(obs, values, "upper"),
                "null_iterations": len(values),
            }
        rows.append(add_fraction_percent_columns(row))
    return rows


def collect_validation(exp_dir: Path, chroms: list[str]) -> None:
    rows = []
    for chrom in chroms:
        path = exp_dir / "metadata" / f"{chrom}.validation.json"
        if path.exists():
            rows.append(json.loads(path.read_text()))
    if rows:
        write_tsv(exp_dir / "metadata" / "validation_summary.tsv", rows)


def write_metric_tables(out_dir: Path, counts, suffix: str = "") -> None:
    write_tsv(
        out_dir / f"breakpoint_arm_enrichment{suffix}.tsv",
        make_metric_rows(
            counts,
            ["any_arm_breakpoint", "exactly_one_breakpoint_in_arm", "both_breakpoints_in_arms"],
            ["circular_shift_null"],
        ),
    )
    write_tsv(
        out_dir / f"paired_arm_breakpoint_enrichment{suffix}.tsv",
        make_metric_rows(counts, ["same_ir_paired_arm_breakpoint"], ["circular_shift_null", "ir_pairing_null"]),
    )
    write_tsv(
        out_dir / f"single_arm_breakpoint_enrichment{suffix}.tsv",
        make_metric_rows(counts, ["single_arm_breakpoint_outside_same_ir"], ["circular_shift_null"]),
    )


def write_by_chrom_tables(exp_dir: Path, chroms: list[str], max_pairing_iterations: int = 0, pairing_source_dir: Path | None = None) -> None:
    out_dir = exp_dir / "results"

    breakpoint_rows = []
    paired_rows = []
    single_rows = []
    homology_rows = []
    boundary_rows = []
    for chrom in chroms:
        counts = collect_counts(exp_dir, [chrom], max_pairing_iterations, pairing_source_dir)
        breakpoint_rows.extend(
            add_chrom(
                make_metric_rows(
                    counts,
                    ["any_arm_breakpoint", "exactly_one_breakpoint_in_arm", "both_breakpoints_in_arms"],
                    ["circular_shift_null"],
                ),
                chrom,
            )
        )
        paired_rows.extend(
            add_chrom(
                make_metric_rows(counts, ["same_ir_paired_arm_breakpoint"], ["circular_shift_null", "ir_pairing_null"]),
                chrom,
            )
        )
        single_rows.extend(
            add_chrom(
                make_metric_rows(counts, ["single_arm_breakpoint_outside_same_ir"], ["circular_shift_null"]),
                chrom,
            )
        )
        stats, hist = collect_homology(exp_dir, [chrom], max_pairing_iterations, pairing_source_dir)
        homology_rows.extend(add_chrom(make_homology_rows(stats, hist), chrom))
        boundary_rows.extend(add_chrom(collect_boundary(exp_dir, [chrom]), chrom))

    write_tsv(out_dir / "breakpoint_arm_enrichment_by_chrom.tsv", breakpoint_rows)
    write_tsv(out_dir / "paired_arm_breakpoint_enrichment_by_chrom.tsv", paired_rows)
    write_tsv(out_dir / "single_arm_breakpoint_enrichment_by_chrom.tsv", single_rows)
    write_tsv(out_dir / "homologous_offset_enrichment_by_chrom.tsv", homology_rows)
    write_tsv(out_dir / "ir_boundary_distance_enrichment_by_chrom.tsv", boundary_rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--exp-dir", type=Path, required=True)
    parser.add_argument("--chroms", nargs="*", default=CHROMS)
    parser.add_argument("--max-pairing-iterations", type=int, default=0)
    parser.add_argument("--pairing-source-dir", type=Path)
    args = parser.parse_args()

    counts = collect_counts(args.exp_dir, args.chroms, args.max_pairing_iterations, args.pairing_source_dir)
    out_dir = args.exp_dir / "results"
    write_metric_tables(out_dir, counts)
    hom_stats, hom_hist = collect_homology(args.exp_dir, args.chroms, args.max_pairing_iterations, args.pairing_source_dir)
    write_tsv(out_dir / "homologous_offset_enrichment.tsv", make_homology_rows(hom_stats, hom_hist))
    write_tsv(out_dir / "homologous_offset_distribution.tsv", make_homology_distribution_rows(hom_hist))
    write_tsv(out_dir / "ir_boundary_distance_enrichment.tsv", collect_boundary(args.exp_dir, args.chroms))
    write_by_chrom_tables(args.exp_dir, args.chroms, args.max_pairing_iterations, args.pairing_source_dir)
    collect_validation(args.exp_dir, args.chroms)
    (args.exp_dir / "metadata" / "collection_config.json").write_text(
        json.dumps(
            {
                "chroms": args.chroms,
                "circular_shift_iterations_collected": "all_available",
                "max_pairing_iterations_collected": args.max_pairing_iterations or "all_available",
                "pairing_source_dir": str(args.pairing_source_dir) if args.pairing_source_dir else None,
                "partial_or_malformed_rows_skipped": True,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    print(f"wrote collected tables under {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
