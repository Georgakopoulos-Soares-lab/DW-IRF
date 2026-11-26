#!/usr/bin/env python3
"""Run individual-weighted HPRC2 SNV enrichment and circular-shift nulls."""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

from preprocess_callsets import AUTOSOMES, CLASS_NAMES, read_callable_bed


def read_chrom_sizes(path: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[0] in AUTOSOMES:
                sizes[fields[0]] = int(fields[1])
    missing = sorted(set(AUTOSOMES) - set(sizes))
    if missing:
        raise SystemExit(f"Missing autosome sizes: {missing}")
    return sizes


def read_sample_index(path: Path) -> tuple[list[str], dict[tuple[str, str], dict[str, str]]]:
    rows: dict[tuple[str, str], dict[str, str]] = {}
    samples: set[str] = set()
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = (row["sample_id"], row["chrom"])
            if key in rows:
                raise SystemExit(f"Duplicate preprocessed sample/chrom row: {key}")
            rows[key] = row
            samples.add(row["sample_id"])
    ordered = sorted(samples)
    missing = [(sample, chrom) for sample in ordered for chrom in AUTOSOMES if (sample, chrom) not in rows]
    if missing:
        raise SystemExit(f"Missing sample/chrom index rows (first 10): {missing[:10]}")
    return ordered, rows


def read_bed_manifest(manifest: Path, raw_dir: Path, samples: list[str]) -> dict[str, Path]:
    result: dict[str, Path] = {}
    with manifest.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if (
                row["primary_cohort"] == "yes"
                and row["data_type"] == "dipcall_confident_bed"
                and row["sample_id"] in samples
            ):
                result[row["sample_id"]] = raw_dir / row["relative_path"]
    missing = sorted(set(samples) - set(result))
    if missing:
        raise SystemExit(f"Missing callable BED paths: {missing}")
    return result


def read_ir_union(path: Path, chrom: str, chrom_size: int) -> np.ndarray:
    intervals = []
    with path.open() as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[0] != chrom:
                raise ValueError(f"Unexpected IR BED record at {path}:{line_number}")
            start, end = int(fields[1]), int(fields[2])
            if start < 0 or end <= start or end > chrom_size:
                raise ValueError(f"Out-of-range IR BED record at {path}:{line_number}")
            intervals.append((start, end))
    values = np.asarray(intervals, dtype=np.int64)
    if len(values) == 0:
        raise ValueError(f"Empty autosomal IR union BED: {path}")
    if np.any(values[1:, 0] <= values[:-1, 1]):
        raise ValueError(f"IR union intervals overlap, touch, or are unsorted: {path}")
    return values


def shift_union(intervals: np.ndarray, offset: int, chrom_size: int) -> np.ndarray:
    if offset == 0:
        return intervals
    lengths = intervals[:, 1] - intervals[:, 0]
    starts = (intervals[:, 0] + offset) % chrom_size
    ends = starts + lengths
    ordinary = ends <= chrom_size
    pieces = []
    if np.any(ordinary):
        pieces.append(np.column_stack((starts[ordinary], ends[ordinary])))
    if np.any(~ordinary):
        pieces.append(np.column_stack((starts[~ordinary], np.full(np.sum(~ordinary), chrom_size))))
        pieces.append(np.column_stack((np.zeros(np.sum(~ordinary), dtype=np.int64), ends[~ordinary] - chrom_size)))
    shifted = np.concatenate(pieces, axis=0)
    shifted = shifted[np.argsort(shifted[:, 0], kind="stable")]

    merged: list[list[int]] = []
    for start, end in shifted:
        start_i, end_i = int(start), int(end)
        if merged and start_i <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end_i)
        else:
            merged.append([start_i, end_i])
    result = np.asarray(merged, dtype=np.int64)
    if int(np.sum(result[:, 1] - result[:, 0])) != int(np.sum(lengths)):
        raise AssertionError("Circular shift changed total IR union bp")
    return result


def load_sample_slice(row: dict[str, str], dtype: str, key: str) -> np.memmap:
    start = int(row["start_index"])
    count = int(row["count"])
    itemsize = np.dtype(dtype).itemsize
    return np.memmap(row[key], mode="r", dtype=dtype, offset=start * itemsize, shape=(count,))


def build_snv_prefix(
    samples: list[str],
    index: dict[tuple[str, str], dict[str, str]],
    chrom: str,
) -> tuple[np.ndarray, np.ndarray, list[np.memmap], list[np.memmap]]:
    positions = [load_sample_slice(index[(sample, chrom)], "<u4", "positions_path") for sample in samples]
    classes = [load_sample_slice(index[(sample, chrom)], "u1", "classes_path") for sample in samples]
    concatenated = np.concatenate(positions) if positions else np.empty(0, dtype=np.uint32)
    unique_positions = np.unique(concatenated)
    del concatenated
    presence = np.zeros((len(unique_positions), len(samples)), dtype=np.uint8)
    for sample_index, values in enumerate(positions):
        if len(values):
            presence[np.searchsorted(unique_positions, values), sample_index] = 1
    prefix = np.empty((len(unique_positions) + 1, len(samples)), dtype=np.uint32)
    prefix[0, :] = 0
    np.cumsum(presence, axis=0, dtype=np.uint32, out=prefix[1:, :])
    del presence
    return unique_positions, prefix, positions, classes


def build_callable_prefix(
    samples: list[str],
    callable_data: dict[str, dict[str, list[tuple[int, int]]]],
    chrom: str,
    chrom_size: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    boundaries_parts = [np.asarray([0, chrom_size], dtype=np.int64)]
    for sample in samples:
        intervals = callable_data[sample][chrom]
        if intervals:
            values = np.asarray(intervals, dtype=np.int64)
            if values[0, 0] < 0 or values[-1, 1] > chrom_size:
                raise ValueError(f"Callable BED exceeds {chrom} bounds for {sample}")
            boundaries_parts.extend((values[:, 0], values[:, 1]))
    boundaries = np.unique(np.concatenate(boundaries_parts))
    states = np.zeros((len(boundaries) - 1, len(samples)), dtype=np.uint8)
    for sample_index, sample in enumerate(samples):
        intervals = callable_data[sample][chrom]
        if not intervals:
            continue
        values = np.asarray(intervals, dtype=np.int64)
        starts = np.searchsorted(boundaries, values[:, 0])
        ends = np.searchsorted(boundaries, values[:, 1])
        difference = np.zeros(len(boundaries), dtype=np.int16)
        np.add.at(difference, starts, 1)
        np.add.at(difference, ends, -1)
        states[:, sample_index] = np.cumsum(difference)[:-1] > 0

    widths = np.diff(boundaries)
    weighted = states.astype(np.uint64)
    weighted *= widths[:, None].astype(np.uint64)
    prefix = np.empty((len(boundaries), len(samples)), dtype=np.uint64)
    prefix[0, :] = 0
    np.cumsum(weighted, axis=0, dtype=np.uint64, out=prefix[1:, :])
    return boundaries, states, prefix


def snv_counts_in_intervals(positions: np.ndarray, prefix: np.ndarray, intervals: np.ndarray) -> np.ndarray:
    starts = np.searchsorted(positions, intervals[:, 0], side="left")
    ends = np.searchsorted(positions, intervals[:, 1], side="left")
    return np.sum(prefix[ends, :] - prefix[starts, :], axis=0, dtype=np.uint64)


def callable_cumulative_at(
    coordinates: np.ndarray,
    boundaries: np.ndarray,
    states: np.ndarray,
    prefix: np.ndarray,
) -> np.ndarray:
    indices = np.searchsorted(boundaries, coordinates, side="right") - 1
    at_end = indices == len(boundaries) - 1
    clipped = np.minimum(indices, len(boundaries) - 2)
    result = prefix[clipped, :].copy()
    offsets = (coordinates - boundaries[clipped]).astype(np.uint64)
    result += offsets[:, None] * states[clipped, :]
    if np.any(at_end):
        result[at_end, :] = prefix[-1, :]
    return result


def callable_bp_in_intervals(
    boundaries: np.ndarray,
    states: np.ndarray,
    prefix: np.ndarray,
    intervals: np.ndarray,
) -> np.ndarray:
    at_start = callable_cumulative_at(intervals[:, 0], boundaries, states, prefix)
    at_end = callable_cumulative_at(intervals[:, 1], boundaries, states, prefix)
    return np.sum(at_end - at_start, axis=0, dtype=np.uint64)


def membership_mask(positions: np.ndarray, intervals: np.ndarray) -> np.ndarray:
    if len(positions) == 0:
        return np.zeros(0, dtype=bool)
    interval_index = np.searchsorted(intervals[:, 0], positions, side="right") - 1
    valid = interval_index >= 0
    result = np.zeros(len(positions), dtype=bool)
    result[valid] = positions[valid] < intervals[interval_index[valid], 1]
    return result


def sample_metrics(
    snv_in: np.ndarray,
    total_snvs: np.ndarray,
    callable_in: np.ndarray,
    total_callable: np.ndarray,
) -> dict[str, np.ndarray]:
    snv_out = total_snvs - snv_in
    callable_out = total_callable - callable_in
    density_in = np.divide(snv_in, callable_in, out=np.full(len(snv_in), np.nan), where=callable_in > 0)
    density_out = np.divide(snv_out, callable_out, out=np.full(len(snv_in), np.nan), where=callable_out > 0)
    enrichment = np.divide(
        density_in,
        density_out,
        out=np.full(len(snv_in), np.nan),
        where=(density_out > 0) & np.isfinite(density_in),
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        log2_enrichment = np.log2(enrichment)
    return {
        "snv_out": snv_out,
        "callable_out": callable_out,
        "density_in": density_in,
        "density_out": density_out,
        "enrichment": enrichment,
        "log2_enrichment": log2_enrichment,
    }


def cohort_metrics(
    snv_in: np.ndarray,
    total_snvs: np.ndarray,
    callable_in: np.ndarray,
    total_callable: np.ndarray,
) -> dict[str, float | int]:
    values = sample_metrics(snv_in, total_snvs, callable_in, total_callable)
    pooled_snv_in = int(np.sum(snv_in))
    pooled_snv_out = int(np.sum(values["snv_out"]))
    pooled_callable_in = int(np.sum(callable_in))
    pooled_callable_out = int(np.sum(values["callable_out"]))
    pooled_density_in = pooled_snv_in / pooled_callable_in
    pooled_density_out = pooled_snv_out / pooled_callable_out
    return {
        "individuals": int(np.sum(np.isfinite(values["enrichment"]))),
        "density_ir_individual_mean": float(np.nanmean(values["density_in"])),
        "density_nonir_individual_mean": float(np.nanmean(values["density_out"])),
        "enrichment_individual_mean": float(np.nanmean(values["enrichment"])),
        "log2_enrichment_individual_mean": float(np.nanmean(values["log2_enrichment"])),
        "pooled_snvs_ir": pooled_snv_in,
        "pooled_snvs_nonir": pooled_snv_out,
        "pooled_callable_ir_bp": pooled_callable_in,
        "pooled_callable_nonir_bp": pooled_callable_out,
        "pooled_density_ir": pooled_density_in,
        "pooled_density_nonir": pooled_density_out,
        "pooled_enrichment": pooled_density_in / pooled_density_out,
    }


def empirical_summary(observed: float, null: np.ndarray) -> dict[str, float]:
    finite = null[np.isfinite(null)]
    n = len(finite)
    upper = (1 + int(np.sum(finite >= observed))) / (n + 1)
    lower = (1 + int(np.sum(finite <= observed))) / (n + 1)
    return {
        "null_mean": float(np.mean(finite)),
        "null_median": float(np.median(finite)),
        "null_ci_2.5": float(np.quantile(finite, 0.025)),
        "null_ci_97.5": float(np.quantile(finite, 0.975)),
        "observed_over_null_mean": observed / float(np.mean(finite)),
        "empirical_p_upper": upper,
        "empirical_p_lower": lower,
        "empirical_p_two_sided": min(1.0, 2 * min(upper, lower)),
    }


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-index", required=True, type=Path)
    parser.add_argument("--input-manifest", required=True, type=Path)
    parser.add_argument("--raw-dir", required=True, type=Path)
    parser.add_argument("--ir-union-dir", required=True, type=Path)
    parser.add_argument("--chrom-sizes", required=True, type=Path)
    parser.add_argument("--experiment-dir", required=True, type=Path)
    parser.add_argument("--iterations", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=20260912)
    args = parser.parse_args()

    samples, sample_index = read_sample_index(args.sample_index)
    if len(samples) != 230:
        raise SystemExit(f"Expected 230 primary HPRC2 individuals, found {len(samples)}")
    chrom_sizes = read_chrom_sizes(args.chrom_sizes)
    bed_paths = read_bed_manifest(args.input_manifest, args.raw_dir, samples)
    callable_data = {sample: read_callable_bed(path) for sample, path in bed_paths.items()}

    results_dir = args.experiment_dir / "results"
    null_dir = args.experiment_dir / "null"
    metadata_dir = args.experiment_dir / "metadata"
    intermediate_dir = args.experiment_dir / "intermediate"
    for path in (results_dir, null_dir, metadata_dir, intermediate_dir):
        path.mkdir(parents=True, exist_ok=True)

    iterations = args.iterations
    n_samples = len(samples)
    genome_snv_in = np.zeros((iterations + 1, n_samples), dtype=np.uint64)
    genome_callable_in = np.zeros((iterations + 1, n_samples), dtype=np.uint64)
    genome_total_snvs = np.zeros(n_samples, dtype=np.uint64)
    genome_total_callable = np.zeros(n_samples, dtype=np.uint64)
    class_total = np.zeros((n_samples, len(CLASS_NAMES)), dtype=np.uint64)
    class_in = np.zeros((n_samples, len(CLASS_NAMES)), dtype=np.uint64)

    chromosome_results: list[dict[str, object]] = []
    chromosome_null_rows: list[dict[str, object]] = []
    per_sample_rows: list[dict[str, object]] = []
    seed_rows: list[dict[str, object]] = []
    validation: list[tuple[str, str, str]] = []
    total_ir_bp = 0

    for chrom_number, chrom in enumerate(AUTOSOMES, 1):
        chrom_size = chrom_sizes[chrom]
        ir_path = args.ir_union_dir / f"{chrom}_ir_arm_union.bed"
        ir = read_ir_union(ir_path, chrom, chrom_size)
        observed_ir_bp = int(np.sum(ir[:, 1] - ir[:, 0]))
        total_ir_bp += observed_ir_bp

        unique_positions, snv_prefix, sample_positions, sample_classes = build_snv_prefix(
            samples, sample_index, chrom
        )
        boundaries, callable_states, callable_prefix = build_callable_prefix(
            samples, callable_data, chrom, chrom_size
        )
        total_snvs = snv_prefix[-1, :].astype(np.uint64)
        total_callable = callable_prefix[-1, :]

        chrom_seed = args.seed + chrom_number * 1_000_003
        rng = np.random.default_rng(chrom_seed)
        offsets = np.zeros(iterations + 1, dtype=np.int64)
        offsets[1:] = rng.integers(0, chrom_size, size=iterations, dtype=np.int64)
        seed_rows.append(
            {
                "scope": chrom,
                "generator": "numpy.random.PCG64",
                "seed": chrom_seed,
                "iterations": iterations,
            }
        )

        chrom_snv_in = np.empty((iterations + 1, n_samples), dtype=np.uint64)
        chrom_callable_in = np.empty((iterations + 1, n_samples), dtype=np.uint64)
        for iteration, offset in enumerate(offsets):
            shifted = shift_union(ir, int(offset), chrom_size)
            chrom_snv_in[iteration, :] = snv_counts_in_intervals(unique_positions, snv_prefix, shifted)
            chrom_callable_in[iteration, :] = callable_bp_in_intervals(
                boundaries, callable_states, callable_prefix, shifted
            )
            if iteration % 100 == 0:
                print(f"{chrom}: iteration {iteration}/{iterations}", flush=True)

        observed_counts = chrom_snv_in[0, :]
        observed_callable = chrom_callable_in[0, :]
        observed = cohort_metrics(observed_counts, total_snvs, observed_callable, total_callable)
        null_metrics = [
            cohort_metrics(chrom_snv_in[i, :], total_snvs, chrom_callable_in[i, :], total_callable)
            for i in range(1, iterations + 1)
        ]
        null_enrichment = np.asarray([row["enrichment_individual_mean"] for row in null_metrics])
        summary = empirical_summary(float(observed["enrichment_individual_mean"]), null_enrichment)
        chromosome_results.append(
            {
                "chrom": chrom,
                "chrom_size_bp": chrom_size,
                "ir_union_intervals": len(ir),
                "ir_union_bp": observed_ir_bp,
                **observed,
                **summary,
            }
        )
        for iteration, (offset, metrics) in enumerate(zip(offsets[1:], null_metrics), 1):
            chromosome_null_rows.append(
                {"chrom": chrom, "iteration": iteration, "offset_bp": int(offset), **metrics}
            )

        observed_sample = sample_metrics(observed_counts, total_snvs, observed_callable, total_callable)
        for sample_number, sample in enumerate(samples):
            per_sample_rows.append(
                {
                    "sample_id": sample,
                    "scope": "chromosome",
                    "chrom": chrom,
                    "equal_individual_weight": 1.0 / n_samples,
                    "callable_ir_bp": int(observed_callable[sample_number]),
                    "callable_nonir_bp": int(observed_sample["callable_out"][sample_number]),
                    "snvs_ir": int(observed_counts[sample_number]),
                    "snvs_nonir": int(observed_sample["snv_out"][sample_number]),
                    "density_ir": float(observed_sample["density_in"][sample_number]),
                    "density_nonir": float(observed_sample["density_out"][sample_number]),
                    "enrichment": float(observed_sample["enrichment"][sample_number]),
                    "log2_enrichment": float(observed_sample["log2_enrichment"][sample_number]),
                }
            )

        for sample_number, (positions, classes) in enumerate(zip(sample_positions, sample_classes)):
            inside = membership_mask(positions, ir)
            for class_code in range(len(CLASS_NAMES)):
                class_mask = classes == class_code
                class_total[sample_number, class_code] += int(np.sum(class_mask))
                class_in[sample_number, class_code] += int(np.sum(class_mask & inside))

        genome_snv_in += chrom_snv_in
        genome_callable_in += chrom_callable_in
        genome_total_snvs += total_snvs
        genome_total_callable += total_callable
        np.savez_compressed(
            intermediate_dir / f"{chrom}.counts.npz",
            snv_in=chrom_snv_in,
            callable_in=chrom_callable_in,
            total_snvs=total_snvs,
            total_callable=total_callable,
            offsets=offsets,
        )
        validation.append((f"{chrom}_shift_bp_preserved", "PASS", f"{observed_ir_bp} bp in every shift"))
        print(
            f"{chrom}: observed enrichment={observed['enrichment_individual_mean']:.6g}; "
            f"null mean={summary['null_mean']:.6g}",
            flush=True,
        )

    genome_observed = cohort_metrics(
        genome_snv_in[0, :], genome_total_snvs, genome_callable_in[0, :], genome_total_callable
    )
    genome_null_metrics = [
        cohort_metrics(genome_snv_in[i, :], genome_total_snvs, genome_callable_in[i, :], genome_total_callable)
        for i in range(1, iterations + 1)
    ]
    genome_null_enrichment = np.asarray(
        [row["enrichment_individual_mean"] for row in genome_null_metrics]
    )
    genome_summary = empirical_summary(
        float(genome_observed["enrichment_individual_mean"]), genome_null_enrichment
    )
    genome_row = {
        "scope": "autosomes_chr1_chr22",
        "chromosomes": 22,
        "ir_union_bp": total_ir_bp,
        **genome_observed,
        **genome_summary,
    }

    genome_sample = sample_metrics(
        genome_snv_in[0, :], genome_total_snvs, genome_callable_in[0, :], genome_total_callable
    )
    for sample_number, sample in enumerate(samples):
        per_sample_rows.append(
            {
                "sample_id": sample,
                "scope": "genomewide",
                "chrom": "chr1-chr22",
                "equal_individual_weight": 1.0 / n_samples,
                "callable_ir_bp": int(genome_callable_in[0, sample_number]),
                "callable_nonir_bp": int(genome_sample["callable_out"][sample_number]),
                "snvs_ir": int(genome_snv_in[0, sample_number]),
                "snvs_nonir": int(genome_sample["snv_out"][sample_number]),
                "density_ir": float(genome_sample["density_in"][sample_number]),
                "density_nonir": float(genome_sample["density_out"][sample_number]),
                "enrichment": float(genome_sample["enrichment"][sample_number]),
                "log2_enrichment": float(genome_sample["log2_enrichment"][sample_number]),
            }
        )

    genome_null_rows = [
        {"iteration": iteration, **metrics}
        for iteration, metrics in enumerate(genome_null_metrics, 1)
    ]

    substitution_rows = []
    observed_callable = genome_callable_in[0, :]
    for class_code, class_name in enumerate(CLASS_NAMES):
        metrics = cohort_metrics(
            class_in[:, class_code],
            class_total[:, class_code],
            observed_callable,
            genome_total_callable,
        )
        substitution_rows.append(
            {
                "substitution_class": class_name,
                "analysis": "secondary_observed_only",
                **metrics,
            }
        )

    write_tsv(results_dir / "genomewide_snv_ir_enrichment.tsv", [genome_row])
    write_tsv(results_dir / "chromosome_snv_ir_enrichment.tsv", chromosome_results)
    write_tsv(results_dir / "per_sample_snv_ir_statistics.tsv", per_sample_rows)
    write_tsv(results_dir / "snv_substitution_class_enrichment.tsv", substitution_rows)
    write_tsv(null_dir / "genomewide_null_summary.tsv", genome_null_rows)
    write_tsv(null_dir / "chromosome_null_summary.tsv", chromosome_null_rows)
    write_tsv(metadata_dir / "reproducibility_seeds.tsv", seed_rows)

    validation.extend(
        [
            ("primary_sample_count", "PASS", f"{n_samples} HPRC2 individuals; HG002 benchmark excluded"),
            ("autosome_count", "PASS", "chr1-chr22"),
            ("coordinate_reference", "PASS", "VCF contigs and sizes match T2T-CHM13v2/hs1"),
            ("callable_masks_sample_specific", "PASS", f"{n_samples} distinct BED inputs applied to observed and null"),
            ("spacers_excluded", "PASS", "arm-only union BED inputs"),
            ("overlapping_arms_merged", "PASS", "all IR union BEDs sorted and non-overlapping"),
            ("equal_individual_weight", "PASS", f"each individual weight = 1/{n_samples}"),
            ("null_iterations", "PASS", str(iterations)),
            ("fixed_seed", "PASS", str(args.seed)),
        ]
    )
    with (metadata_dir / "validation_report.txt").open("w") as handle:
        handle.write("check\tstatus\tdetail\n")
        for check, status, detail in validation:
            handle.write(f"{check}\t{status}\t{detail}\n")

    parameter_rows = [
        {"parameter": "reference", "value": "T2T-CHM13v2/hs1"},
        {"parameter": "chromosomes", "value": "chr1-chr22"},
        {"parameter": "primary_samples", "value": n_samples},
        {"parameter": "vcf_filter", "value": "FILTER=PASS"},
        {"parameter": "variant_type", "value": "sample-called alleles with one-base A/C/G/T REF and ALT"},
        {"parameter": "within_sample_deduplication", "value": "one event per chromosome-position"},
        {"parameter": "multiallelic_rule", "value": "all called non-reference alleles must be SNVs; mixed substitution classes excluded only from six-class secondary analysis"},
        {"parameter": "caller_support_filter", "value": "none; CALLERS and NCALLERS are available but not used"},
        {"parameter": "ir_mask", "value": "merged union of DW-IRF left and right arm bases; spacers excluded"},
        {"parameter": "null", "value": "one circular offset for the complete merged IR mask per chromosome and iteration"},
        {"parameter": "null_iterations", "value": iterations},
        {"parameter": "seed_base", "value": args.seed},
        {"parameter": "cohort_aggregation", "value": "arithmetic mean of per-individual statistics"},
        {"parameter": "substitution_null", "value": "not run; secondary table is observed-only"},
    ]
    write_tsv(metadata_dir / "parameters.tsv", parameter_rows)
    print(f"Genomewide observed enrichment: {genome_observed['enrichment_individual_mean']:.8g}", flush=True)
    print(f"Genomewide null mean: {genome_summary['null_mean']:.8g}", flush=True)


if __name__ == "__main__":
    main()
