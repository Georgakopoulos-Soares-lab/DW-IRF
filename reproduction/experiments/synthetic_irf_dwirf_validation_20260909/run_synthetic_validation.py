#!/usr/bin/env python3
"""Synthetic DW-IRF vs original IRF validation experiment.

The experiment inserts known imperfect inverted repeats into two backgrounds:
random DNA and a chr21-derived human sequence window. It then runs original IRF
once per background and DW-IRF across the exact expected displacement values.
Recovery is scored against the known arm coordinates.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import random
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

cache_root = Path(os.environ.get("TMPDIR", "/tmp")) / "repeat_finder_synthetic_validation_cache"
os.environ.setdefault("MPLCONFIGDIR", str(cache_root / "matplotlib"))
os.environ.setdefault("XDG_CACHE_HOME", str(cache_root / "xdg"))

import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


EXP_DIR = Path(__file__).resolve().parent
REPO_ROOT = EXP_DIR.parents[1]
RESULTS = EXP_DIR / "results"
INPUTS = EXP_DIR / "inputs"
RUNS = EXP_DIR / "runs"
PLOTS = RESULTS / "plots"

sys.path.insert(0, str(REPO_ROOT / "scripts" / "analysis"))
from figure_style import COLORS, FIGURE_WIDTHS, apply_paper_theme, clean_axes, save_figure


SCORING_ARGS = ["2", "7", "7", "80", "10", "50"]
ARM_LENGTHS = [1_000, 5_000, 10_000, 25_000]
SPACER_LENGTHS = [1_000, 10_000, 50_000, 100_000]
REGIMES = [
    ("perfect", 0.00, 0.00),
    ("mild_substitution", 0.03, 0.00),
    ("mild_substitution_indel", 0.03, 0.01),
    ("hard_substitution_indel", 0.08, 0.02),
]
DNA = "ACGT"
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def log(message: str) -> None:
    print(f"[synthetic_validation] {message}", flush=True)


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1].upper()


def random_dna(rng: random.Random, length: int, gc: float = 0.42) -> str:
    at = (1.0 - gc) / 2.0
    probs = [at, gc / 2.0, gc / 2.0, at]
    return "".join(rng.choices(DNA, weights=probs, k=length))


def mutate_arm(rng: random.Random, seq: str, substitution_rate: float, indel_rate: float) -> str:
    out: list[str] = []
    for base in seq:
        if rng.random() < indel_rate / 2.0:
            continue
        if rng.random() < substitution_rate:
            choices = [b for b in DNA if b != base]
            base = rng.choice(choices)
        out.append(base)
        if rng.random() < indel_rate / 2.0:
            out.append(rng.choice(DNA))
    return "".join(out)


def read_fasta(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    chunks: list[str] = []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                continue
            chunks.append(line.strip().upper())
    return "".join(chunks)


def best_human_window(seq: str, length: int, step: int, rng: random.Random) -> tuple[int, str]:
    best: list[tuple[float, float, int]] = []
    for start in range(0, max(1, len(seq) - length + 1), step):
        window = seq[start : start + length]
        if len(window) < length:
            continue
        n_frac = window.count("N") / length
        gc = (window.count("G") + window.count("C")) / max(1, length - window.count("N"))
        best.append((n_frac, abs(gc - 0.42), start))
    if not best:
        raise ValueError("No human background window could be selected")
    best.sort()
    start = best[0][2]
    window = list(seq[start : start + length])
    for i, base in enumerate(window):
        if base not in DNA:
            window[i] = rng.choice(DNA)
    return start, "".join(window)


def write_fasta(path: Path, name: str, seq: str, width: int = 80) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as out:
        out.write(f">{name}\n")
        for i in range(0, len(seq), width):
            out.write(seq[i : i + width] + "\n")


def insertion_design(replicates_per_condition: int) -> list[tuple[int, int, str, float, float, int]]:
    rows = []
    for arm in ARM_LENGTHS:
        for spacer in SPACER_LENGTHS:
            for regime, sub_rate, indel_rate in REGIMES:
                for replicate in range(1, replicates_per_condition + 1):
                    rows.append((arm, spacer, regime, sub_rate, indel_rate, replicate))
    return rows


def make_background(kind: str, needed_bp: int, rng: random.Random, human_fasta: Path) -> tuple[str, dict[str, object]]:
    if kind == "random":
        return random_dna(rng, needed_bp), {
            "background": kind,
            "source": "iid_random_dna",
            "gc": 0.42,
            "length_bp": needed_bp,
        }
    human = read_fasta(human_fasta)
    start, window = best_human_window(human, needed_bp, step=100_000, rng=rng)
    return window, {
        "background": kind,
        "source": str(human_fasta),
        "source_chrom": "chr21",
        "source_start_0based": start,
        "source_end_0based": start + needed_bp,
        "length_bp": needed_bp,
    }


def generate_dataset(kind: str, args: argparse.Namespace) -> tuple[Path, Path, dict[str, object]]:
    rng = random.Random(args.seed + (0 if kind == "random" else 10_000))
    design = insertion_design(args.replicates_per_condition)
    max_insert_bp = sum((2 * arm + spacer + int(0.05 * arm) + args.flank_bp) for arm, spacer, *_ in design)
    background, meta = make_background(kind, max_insert_bp + args.flank_bp, rng, args.human_fasta)
    pieces: list[str] = []
    truth_rows: list[dict[str, object]] = []
    cursor = 0
    for idx, (arm, spacer, regime, sub_rate, indel_rate, replicate) in enumerate(design, start=1):
        flank = background[cursor : cursor + args.flank_bp]
        pieces.append(flank)
        pos_0 = sum(len(p) for p in pieces)
        left = random_dna(rng, arm, gc=args.insert_gc)
        right_perfect = revcomp(left)
        right = mutate_arm(rng, right_perfect, sub_rate, indel_rate)
        spacer_seq = background[cursor + args.flank_bp : cursor + args.flank_bp + spacer]
        if len(spacer_seq) < spacer:
            spacer_seq += random_dna(rng, spacer - len(spacer_seq), gc=args.insert_gc)
        pieces.extend([left, spacer_seq, right])
        left_start_1 = pos_0 + 1
        left_end_1 = pos_0 + len(left)
        right_start_1 = pos_0 + len(left) + spacer + 1
        right_end_1 = right_start_1 + len(right) - 1
        truth_rows.append(
            {
                "truth_id": f"{kind}_ir_{idx:03d}",
                "background": kind,
                "chrom": kind,
                "arm_length": arm,
                "spacer_length": spacer,
                "right_arm_length": len(right),
                "regime": regime,
                "substitution_rate": sub_rate,
                "indel_rate": indel_rate,
                "replicate": replicate,
                "expected_d": arm + spacer,
                "left_start": left_start_1,
                "left_end": left_end_1,
                "right_start": right_start_1,
                "right_end": right_end_1,
            }
        )
        cursor += args.flank_bp + spacer
    pieces.append(background[cursor : cursor + args.flank_bp])
    seq = "".join(pieces)
    fasta = INPUTS / f"{kind}.synthetic_ir_validation.fa"
    truth = INPUTS / f"{kind}.truth.tsv"
    write_fasta(fasta, kind, seq)
    write_table(truth, truth_rows)
    meta.update(
        {
            "truth_rows": len(truth_rows),
            "fasta": str(fasta),
            "truth": str(truth),
            "final_length_bp": len(seq),
            "flank_bp": args.flank_bp,
            "insert_gc": args.insert_gc,
            "seed": args.seed,
            "replicates_per_condition": args.replicates_per_condition,
        }
    )
    (INPUTS / f"{kind}.metadata.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
    return fasta, truth, meta


def write_table(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_measured(
    cmd: list[str],
    cwd: Path,
    stdout: Path,
    stderr: Path,
    usage_json: Path,
    timeout_seconds: int,
    env: dict[str, str] | None = None,
) -> dict[str, object]:
    helper = REPO_ROOT / "experiments/chry_irf_dwirf_benchmark_linear_20260721/measure_command.py"
    full_cmd = [
        sys.executable,
        str(helper),
        "--cwd",
        str(cwd),
        "--stdout",
        str(stdout),
        "--stderr",
        str(stderr),
        "--json",
        str(usage_json),
        "--timeout-seconds",
        str(timeout_seconds),
        "--max-address-space-mb",
        "0",
        "--",
        *cmd,
    ]
    subprocess.run(full_cmd, cwd=REPO_ROOT, env=env, check=False)
    if usage_json.exists():
        return json.loads(usage_json.read_text())
    return {"returncode": 1, "timed_out": False, "runtime_seconds": math.nan, "peak_rss_mb": math.nan}


def parse_calls(path: Path, method: str, background: str, run_id: str, min_arm: int) -> list[dict[str, object]]:
    calls: list[dict[str, object]] = []
    if not path.exists():
        return calls
    with path.open(errors="replace") as handle:
        for line_id, line in enumerate(handle, start=1):
            parts = line.split()
            if len(parts) < 10:
                continue
            try:
                left_start = int(float(parts[0]))
                left_end = int(float(parts[1]))
                left_len = int(float(parts[2]))
                right_start = int(float(parts[3]))
                right_end = int(float(parts[4]))
                right_len = int(float(parts[5]))
                spacer = int(float(parts[6]))
                identity = float(parts[7])
                indel_pct = float(parts[8])
                score = float(parts[9])
            except ValueError:
                continue
            if min(left_len, right_len) < min_arm:
                continue
            calls.append(
                {
                    "method": method,
                    "background": background,
                    "run_id": run_id,
                    "source_line": line_id,
                    "left_start": left_start,
                    "left_end": left_end,
                    "right_start": right_start,
                    "right_end": right_end,
                    "arm_len_left": left_len,
                    "arm_len_right": right_len,
                    "spacer_len": spacer,
                    "identity": identity,
                    "indel_pct": indel_pct,
                    "score": score,
                }
            )
    return calls


def dedup_calls(calls: list[dict[str, object]]) -> list[dict[str, object]]:
    best: dict[tuple[object, ...], dict[str, object]] = {}
    for call in calls:
        key = (
            call["method"],
            call["background"],
            call["left_start"],
            call["left_end"],
            call["right_start"],
            call["right_end"],
        )
        if key not in best or float(call["score"]) > float(best[key]["score"]):
            best[key] = call
    return list(best.values())


def run_original_irf(background: str, fasta: Path, args: argparse.Namespace) -> tuple[list[dict[str, object]], dict[str, object]]:
    run_dir = RUNS / background / "irf_original"
    run_dir.mkdir(parents=True, exist_ok=True)
    local_fasta = run_dir / fasta.name
    if local_fasta.exists() or local_fasta.is_symlink():
        local_fasta.unlink()
    local_fasta.symlink_to(fasta.resolve())
    max_d = max(arm + spacer for arm in ARM_LENGTHS for spacer in SPACER_LENGTHS)
    max_loop = max(SPACER_LENGTHS) + 5_000
    max_length = max(ARM_LENGTHS) + 5_000
    cmd = [
        str(args.irf_binary),
        local_fasta.name,
        *SCORING_ARGS,
        str(max_length),
        str(max_loop),
        "-d",
        "-h",
        "-ngs",
        "-r0",
        "-t4",
        "0",
        "-t5",
        "0",
        "-t7",
        str(max(0, max_d - 4_800)),
    ]
    usage = run_measured(
        cmd,
        run_dir,
        run_dir / "irf.stdout.txt",
        run_dir / "irf.stderr.txt",
        run_dir / "irf.rusage.json",
        args.irf_timeout_seconds,
    )
    calls = parse_calls(run_dir / "irf.stdout.txt", "IRF original", background, "irf_original", args.min_scored_arm)
    usage.update(
        {
            "method": "IRF original",
            "background": background,
            "run_dir": str(run_dir),
            "raw_scored_calls": len(calls),
            "command": cmd,
            "max_length": max_length,
            "max_loop": max_loop,
            "t7": max(0, max_d - 4_800),
        }
    )
    (run_dir / "run_metadata.json").write_text(json.dumps(usage, indent=2, sort_keys=True) + "\n")
    return calls, usage


def run_dwirf(background: str, fasta: Path, args: argparse.Namespace) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    subprocess.run(["make", "-C", str(REPO_ROOT.parent / "algorithms/DW-IRF/full_source"), "dw_irf"], check=True)
    all_calls: list[dict[str, object]] = []
    usage_rows: list[dict[str, object]] = []
    d_values = sorted({arm + spacer for arm in ARM_LENGTHS for spacer in SPACER_LENGTHS})
    for d_value in d_values:
        run_dir = RUNS / background / "dwirf" / f"D{d_value}"
        run_dir.mkdir(parents=True, exist_ok=True)
        env = os.environ.copy()
        env.update(
            {
                "DW_IRF_MIN_REPORT_ARM": str(args.min_scored_arm),
                "DW_IRF_POST_ALIGNOUT_CONTAINMENT": "1",
                "DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS": "1",
                "DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS": str(args.dwirf_window),
                "DW_IRF_DUP_REJECTION_CACHE_RADIUS": str(args.dwirf_window),
                "DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER": "1",
                "DW_IRF_KEEP_ALIGNIN_CANDIDATES": "0",
                "DW_IRF_KEEP_ALIGNOUT_CALLS": "1",
                "DW_IRF_KEEP_RAW_STDOUT": "1",
            }
        )
        cmd = [
            sys.executable,
            str(REPO_ROOT.parent / "algorithms/DW-IRF/run_dw_irf.py"),
            "--fasta",
            str(fasta.resolve()),
            "--D",
            str(d_value),
            "--W",
            str(args.dwirf_window),
            "--interval-size",
            str(args.interval_size),
            "--tuple-index",
            "3",
            "--out-dir",
            str(run_dir),
            "--no-build",
            "--timeout-seconds",
            str(args.dwirf_timeout_seconds),
            "--",
            *SCORING_ARGS,
            str(max(ARM_LENGTHS) + 5_000),
            str(max(SPACER_LENGTHS) + 5_000),
            "-d",
            "-h",
            "-ngs",
            "-r0",
        ]
        usage = run_measured(
            cmd,
            REPO_ROOT,
            run_dir / "dwirf.wrapper.stdout.txt",
            run_dir / "dwirf.wrapper.stderr.txt",
            run_dir / "dwirf.rusage.json",
            args.dwirf_timeout_seconds + 30,
            env=env,
        )
        calls = parse_calls(
            run_dir / "dw_irf.stdout.txt",
            "DW-IRF",
            background,
            f"D{d_value}",
            args.min_scored_arm,
        )
        all_calls.extend(calls)
        usage.update(
            {
                "method": "DW-IRF",
                "background": background,
                "run_id": f"D{d_value}",
                "D": d_value,
                "W": args.dwirf_window,
                "run_dir": str(run_dir),
                "raw_scored_calls": len(calls),
                "command": cmd,
            }
        )
        usage_rows.append(usage)
        (run_dir / "run_metadata.json").write_text(json.dumps(usage, indent=2, sort_keys=True) + "\n")
        if not args.keep_raw_outputs:
            for bulky in [run_dir / "dw_irf.stdout.txt", *run_dir.glob("dw_irf_alignout_calls_D*.tsv")]:
                if bulky.exists():
                    bulky.unlink()
    return all_calls, usage_rows


def overlap_fraction(call_start: int, call_end: int, truth_start: int, truth_end: int) -> float:
    overlap = max(0, min(call_end, truth_end) - max(call_start, truth_start) + 1)
    return overlap / max(1, truth_end - truth_start + 1)


def interval_union_coverage(targets: list[tuple[int, int]], queries: list[tuple[int, int]]) -> tuple[float, int, int]:
    target_bp = sum(max(0, end - start + 1) for start, end in targets)
    if target_bp == 0:
        return math.nan, 0, 0
    covered_bp = 0
    for target_start, target_end in targets:
        pieces = []
        for query_start, query_end in queries:
            start = max(target_start, query_start)
            end = min(target_end, query_end)
            if start <= end:
                pieces.append((start, end))
        if not pieces:
            continue
        pieces.sort()
        merged: list[list[int]] = []
        for start, end in pieces:
            if not merged or start > merged[-1][1] + 1:
                merged.append([start, end])
            else:
                merged[-1][1] = max(merged[-1][1], end)
        covered_bp += sum(end - start + 1 for start, end in merged)
    return covered_bp / target_bp, covered_bp, target_bp


def best_match_for_truth(truth: pd.Series, calls: pd.DataFrame) -> dict[str, object]:
    best: dict[str, object] = {
        "best_call_id": "",
        "best_mean_overlap": 0.0,
        "best_min_overlap": 0.0,
        "best_truth_arm_coverage": 0.0,
        "best_truth_arm_covered_bp": 0,
        "truth_arm_bp": int((truth.left_end - truth.left_start + 1) + (truth.right_end - truth.right_start + 1)),
        "best_identity": math.nan,
        "best_score": math.nan,
        "left_start_error": math.nan,
        "left_end_error": math.nan,
        "right_start_error": math.nan,
        "right_end_error": math.nan,
    }
    if calls.empty:
        return best
    for idx, call in calls.iterrows():
        left = overlap_fraction(call.left_start, call.left_end, truth.left_start, truth.left_end)
        right = overlap_fraction(call.right_start, call.right_end, truth.right_start, truth.right_end)
        min_ov = min(left, right)
        mean_ov = (left + right) / 2.0
        truth_arm_coverage, truth_arm_covered_bp, truth_arm_bp = interval_union_coverage(
            [(truth.left_start, truth.left_end), (truth.right_start, truth.right_end)],
            [(call.left_start, call.left_end), (call.right_start, call.right_end)],
        )
        if (truth_arm_coverage, min_ov, mean_ov, call.score) > (
            best["best_truth_arm_coverage"],
            best["best_min_overlap"],
            best["best_mean_overlap"],
            best["best_score"] if math.isfinite(float(best["best_score"])) else -math.inf,
        ):
            best = {
                "best_call_id": int(idx),
                "best_mean_overlap": mean_ov,
                "best_min_overlap": min_ov,
                "best_truth_arm_coverage": truth_arm_coverage,
                "best_truth_arm_covered_bp": truth_arm_covered_bp,
                "truth_arm_bp": truth_arm_bp,
                "best_identity": call.identity,
                "best_score": call.score,
                "left_start_error": int(call.left_start - truth.left_start),
                "left_end_error": int(call.left_end - truth.left_end),
                "right_start_error": int(call.right_start - truth.right_start),
                "right_end_error": int(call.right_end - truth.right_end),
            }
    return best


def wilson_interval(successes: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return math.nan, math.nan
    p = successes / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) / n) + (z * z / (4.0 * n * n))) / denom
    return max(0.0, center - half), min(1.0, center + half)


def score_recovery(truth_paths: dict[str, Path], calls: list[dict[str, object]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    calls_df = pd.DataFrame(dedup_calls(calls))
    if calls_df.empty:
        calls_df = pd.DataFrame(
            columns=[
                "method",
                "background",
                "left_start",
                "left_end",
                "right_start",
                "right_end",
                "identity",
                "score",
            ]
        )
    truth_df = pd.concat([pd.read_csv(path, sep="\t") for path in truth_paths.values()], axis=0)
    scored_rows = []
    for method in ["IRF original", "DW-IRF"]:
        for truth in truth_df.itertuples(index=False):
            sub = calls_df[(calls_df["method"].eq(method)) & (calls_df["background"].eq(truth.background))]
            best = best_match_for_truth(pd.Series(truth._asdict()), sub)
            scored_rows.append(
                {
                    **truth._asdict(),
                    "method": method,
                    **best,
                    "recovered_paired80": best["best_min_overlap"] >= 0.80,
                    "recovered_arm_coverage80": best["best_truth_arm_coverage"] >= 0.80,
                    "recovered_loose": best["best_min_overlap"] >= 0.50,
                    "recovered_strict": (best["best_min_overlap"] >= 0.80)
                    or (best["best_truth_arm_coverage"] >= 0.80),
                }
            )
    scored = pd.DataFrame(scored_rows)
    summaries = []
    groups = [
        ["method", "background"],
        ["method", "background", "arm_length"],
        ["method", "background", "spacer_length"],
        ["method", "background", "regime"],
    ]
    for group_cols in groups:
        grouped = scored.groupby(group_cols, dropna=False)
        for keys, group in grouped:
            if not isinstance(keys, tuple):
                keys = (keys,)
            loose_n = int(group["recovered_loose"].sum())
            strict_n = int(group["recovered_strict"].sum())
            loose_ci_low, loose_ci_high = wilson_interval(loose_n, len(group))
            strict_ci_low, strict_ci_high = wilson_interval(strict_n, len(group))
            row = dict(zip(group_cols, keys, strict=True))
            row.update(
                {
                    "stratum": "+".join(group_cols),
                    "truth_n": len(group),
                    "recovered_loose_n": loose_n,
                    "recovered_strict_n": strict_n,
                    "recall_loose": float(group["recovered_loose"].mean()),
                    "recall_loose_wilson95_low": loose_ci_low,
                    "recall_loose_wilson95_high": loose_ci_high,
                    "recall_strict": float(group["recovered_strict"].mean()),
                    "recall_strict_wilson95_low": strict_ci_low,
                    "recall_strict_wilson95_high": strict_ci_high,
                    "median_best_min_overlap": float(group["best_min_overlap"].median()),
                }
            )
            summaries.append(row)
    summary = pd.DataFrame(summaries)
    return scored, summary


def summarize_runtime(rows: list[dict[str, object]]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    summary = []
    for (method, background), group in df.groupby(["method", "background"], dropna=False):
        summary.append(
            {
                "method": method,
                "background": background,
                "runs": len(group),
                "returncodes": ",".join(str(x) for x in group["returncode"].tolist()),
                "any_timeout": bool(group["timed_out"].astype(str).str.lower().eq("true").any()),
                "runtime_seconds_total": float(pd.to_numeric(group["runtime_seconds"], errors="coerce").sum()),
                "peak_rss_mb_max": float(pd.to_numeric(group["peak_rss_mb"], errors="coerce").max()),
                "raw_scored_calls_total": int(pd.to_numeric(group["raw_scored_calls"], errors="coerce").fillna(0).sum()),
            }
        )
    return pd.DataFrame(summary)


def summarize_call_burden(scored: pd.DataFrame, calls: list[dict[str, object]]) -> pd.DataFrame:
    calls_df = pd.DataFrame(dedup_calls(calls))
    rows = []
    truth_counts = (
        scored.drop_duplicates(["truth_id", "background"])
        .groupby("background")
        .size()
        .to_dict()
    )
    recovered_counts = (
        scored.groupby(["method", "background"])["recovered_strict"]
        .sum()
        .to_dict()
    )
    methods = ["IRF original", "DW-IRF"]
    backgrounds = sorted(truth_counts)
    for method in methods:
        for background in backgrounds:
            if calls_df.empty:
                dedup_count = 0
            else:
                dedup_count = len(calls_df[calls_df["method"].eq(method) & calls_df["background"].eq(background)])
            truth_n = int(truth_counts[background])
            recovered_n = int(recovered_counts.get((method, background), 0))
            rows.append(
                {
                    "method": method,
                    "background": background,
                    "truth_n": truth_n,
                    "recovered_strict_n": recovered_n,
                    "dedup_scored_calls": dedup_count,
                    "extra_scored_calls_over_truth": max(0, dedup_count - truth_n),
                    "dedup_calls_per_truth": dedup_count / truth_n if truth_n else math.nan,
                }
            )
    return pd.DataFrame(rows)


def plot_results(scored: pd.DataFrame, runtime: pd.DataFrame) -> None:
    apply_paper_theme()
    PLOTS.mkdir(parents=True, exist_ok=True)
    paper_dir = REPO_ROOT / "paper_figures" / "validation"
    paper_dir.mkdir(parents=True, exist_ok=True)
    colors = {"IRF original": COLORS["comparator_purple"], "DW-IRF": COLORS["ir_blue"]}

    recall = (
        scored.groupby(["method", "background", "arm_length"], as_index=False)["recovered_strict"]
        .mean()
        .rename(columns={"recovered_strict": "strict_recall"})
    )
    method_order = ["IRF original", "DW-IRF"]
    background_order = ["random", "chr21"]
    for background, sub in recall.groupby("background"):
        fig, ax = plt.subplots(figsize=(FIGURE_WIDTHS["single"], 2.35), dpi=300)
        x = sorted(sub["arm_length"].unique())
        offsets = {"IRF original": -0.17, "DW-IRF": 0.17}
        width = 0.32
        for method in method_order:
            m = sub[sub["method"].eq(method)].set_index("arm_length")
            ax.bar(
                [i + offsets[method] for i in range(len(x))],
                [m.loc[a, "strict_recall"] if a in m.index else 0 for a in x],
                width=width,
                color=colors[method],
                edgecolor=COLORS["ink"],
                linewidth=0.35,
                label=method,
            )
        ax.set_xticks(range(len(x)))
        ax.set_xticklabels([f"{a//1000} kb" for a in x])
        ax.set_ylim(0, 1.05)
        ax.set_ylabel("80% truth-arm recovery")
        ax.set_xlabel("Inserted arm length")
        ax.set_title(f"{background} background", loc="center")
        clean_axes(ax, grid_axis="y")
        ax.legend(frameon=False, fontsize=6.8, loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=2)
        fig.tight_layout()
        save_figure(fig, PLOTS / f"{background}_strict_recall_by_arm")
        save_figure(fig, paper_dir / f"{background}_strict_recall_by_arm")
        plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(FIGURE_WIDTHS["double"], 2.45), dpi=300, sharey=True)
    for ax, background in zip(axes, background_order, strict=True):
        sub = recall[recall["background"].eq(background)]
        x = sorted(sub["arm_length"].unique())
        offsets = {"IRF original": -0.17, "DW-IRF": 0.17}
        width = 0.32
        for method in method_order:
            m = sub[sub["method"].eq(method)].set_index("arm_length")
            ax.bar(
                [i + offsets[method] for i in range(len(x))],
                [m.loc[a, "strict_recall"] if a in m.index else 0 for a in x],
                width=width,
                color=colors[method],
                edgecolor=COLORS["ink"],
                linewidth=0.35,
                label=method,
            )
        ax.set_xticks(range(len(x)))
        ax.set_xticklabels([f"{a//1000} kb" for a in x])
        ax.set_ylim(0, 1.05)
        ax.set_title(background, loc="center")
        ax.set_xlabel("Inserted arm length")
        clean_axes(ax, grid_axis="y")
    axes[0].set_ylabel("80% truth-arm recovery")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=6.8, loc="lower center", ncol=2)
    fig.suptitle("Synthetic IR recovery by arm length", y=0.995, fontsize=8.6)
    fig.tight_layout(rect=(0, 0.08, 1, 0.94))
    save_figure(fig, PLOTS / "strict_recall_by_arm")
    save_figure(fig, paper_dir / "strict_recall_by_arm")
    plt.close(fig)

    regime_order = ["perfect", "mild_substitution", "mild_substitution_indel", "hard_substitution_indel"]
    regime_labels = ["Perfect", "3% sub.", "3% sub. +\n1% indel", "8% sub. +\n2% indel"]
    recall_regime = (
        scored.groupby(["method", "background", "regime"], as_index=False)["recovered_strict"]
        .mean()
        .rename(columns={"recovered_strict": "strict_recall"})
    )
    fig, axes = plt.subplots(1, 2, figsize=(FIGURE_WIDTHS["double"], 2.45), dpi=300, sharey=True)
    for ax, background in zip(axes, background_order, strict=True):
        sub = recall_regime[recall_regime["background"].eq(background)]
        offsets = {"IRF original": -0.17, "DW-IRF": 0.17}
        width = 0.32
        for method in method_order:
            m = sub[sub["method"].eq(method)].set_index("regime")
            ax.bar(
                [i + offsets[method] for i in range(len(regime_order))],
                [m.loc[r, "strict_recall"] if r in m.index else 0 for r in regime_order],
                width=width,
                color=colors[method],
                edgecolor=COLORS["ink"],
                linewidth=0.35,
                label=method,
            )
        ax.set_xticks(range(len(regime_order)))
        ax.set_xticklabels(regime_labels)
        ax.set_ylim(0, 1.05)
        ax.set_title(background, loc="center")
        ax.set_xlabel("Inserted arm divergence")
        clean_axes(ax, grid_axis="y")
    axes[0].set_ylabel("80% truth-arm recovery")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=6.8, loc="lower center", ncol=2)
    fig.suptitle("Synthetic IR recovery by imperfection regime", y=0.995, fontsize=8.6)
    fig.tight_layout(rect=(0, 0.08, 1, 0.94))
    save_figure(fig, PLOTS / "strict_recall_by_regime")
    save_figure(fig, paper_dir / "strict_recall_by_regime")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(FIGURE_WIDTHS["medium"], 2.6), dpi=300)
    runtime = runtime.copy()
    runtime["background"] = pd.Categorical(runtime["background"], categories=background_order, ordered=True)
    runtime["method"] = pd.Categorical(runtime["method"], categories=method_order, ordered=True)
    runtime = runtime.sort_values(["background", "method"]).reset_index(drop=True)
    runtime["background"] = runtime["background"].astype(str)
    runtime["method"] = runtime["method"].astype(str)
    runtime["label"] = runtime["background"] + "\n" + runtime["method"]
    ax.bar(
        range(len(runtime)),
        runtime["runtime_seconds_total"] / 60.0,
        color=[colors[m] for m in runtime["method"]],
        edgecolor=COLORS["ink"],
        linewidth=0.35,
    )
    ax.set_xticks(range(len(runtime)))
    ax.set_xticklabels(runtime["label"])
    ax.set_ylabel("Runtime (min)")
    ax.set_title("Synthetic validation runtime", loc="center")
    clean_axes(ax, grid_axis="y")
    fig.tight_layout()
    save_figure(fig, PLOTS / "synthetic_validation_runtime")
    save_figure(fig, paper_dir / "synthetic_validation_runtime")
    plt.close(fig)

    burden = summarize_call_burden(scored, pd.read_csv(RESULTS / "all_scored_calls.tsv", sep="\t").to_dict("records"))
    burden["background"] = pd.Categorical(burden["background"], categories=background_order, ordered=True)
    burden["method"] = pd.Categorical(burden["method"], categories=method_order, ordered=True)
    burden = burden.sort_values(["background", "method"]).reset_index(drop=True)
    burden["background"] = burden["background"].astype(str)
    burden["method"] = burden["method"].astype(str)
    fig, ax = plt.subplots(figsize=(FIGURE_WIDTHS["medium"], 2.6), dpi=300)
    burden["label"] = burden["background"] + "\n" + burden["method"]
    ax.bar(
        range(len(burden)),
        burden["dedup_scored_calls"],
        color=[colors[m] for m in burden["method"]],
        edgecolor=COLORS["ink"],
        linewidth=0.35,
    )
    ax.axhline(
        float(burden["truth_n"].iloc[0]),
        color=COLORS["muted_text"],
        lw=0.8,
        linestyle="--",
        label="Inserted truth IRs",
    )
    ax.set_xticks(range(len(burden)))
    ax.set_xticklabels(burden["label"])
    ax.set_ylabel("Deduplicated scored calls")
    ax.set_title("Synthetic validation candidate burden", loc="center")
    clean_axes(ax, grid_axis="y")
    ax.legend(frameon=False, fontsize=6.8, loc="upper right")
    fig.tight_layout()
    save_figure(fig, PLOTS / "synthetic_validation_call_burden")
    save_figure(fig, paper_dir / "synthetic_validation_call_burden")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=20260909)
    data_dir = Path(os.environ.get("DWIRF_DATA_DIR", REPO_ROOT / "data"))
    parser.add_argument("--human-fasta", type=Path, default=data_dir / "raw/chr21.hg38.fa.gz")
    parser.add_argument("--irf-binary", type=Path, help="Path to the upstream IRF 3.09 executable.")
    parser.add_argument("--flank-bp", type=int, default=5_000)
    parser.add_argument("--insert-gc", type=float, default=0.42)
    parser.add_argument("--replicates-per-condition", type=int, default=3)
    parser.add_argument("--min-scored-arm", type=int, default=500)
    parser.add_argument("--dwirf-window", type=int, default=3_000)
    parser.add_argument("--interval-size", type=int, default=1_200)
    parser.add_argument("--irf-timeout-seconds", type=int, default=900)
    parser.add_argument("--dwirf-timeout-seconds", type=int, default=180)
    parser.add_argument("--skip-run", action="store_true", help="Only rescore existing run outputs.")
    parser.add_argument("--keep-raw-outputs", action="store_true")
    args = parser.parse_args()
    if not args.human_fasta.is_file():
        parser.error(f"--human-fasta was not found: {args.human_fasta}")
    if not args.skip_run:
        if args.irf_binary is None or not os.access(args.irf_binary, os.X_OK):
            parser.error("--irf-binary must point to an executable upstream IRF 3.09 binary")
        args.irf_binary = args.irf_binary.resolve()

    RESULTS.mkdir(parents=True, exist_ok=True)
    INPUTS.mkdir(parents=True, exist_ok=True)
    RUNS.mkdir(parents=True, exist_ok=True)

    truth_paths: dict[str, Path] = {}
    fasta_paths: dict[str, Path] = {}
    metadata = {"args": vars(args), "design": []}
    for kind in ["random", "chr21"]:
        fasta, truth, meta = generate_dataset(kind, args)
        fasta_paths[kind] = fasta
        truth_paths[kind] = truth
        metadata["design"].append(meta)
        log(f"Generated {kind}: {fasta} ({meta['final_length_bp']} bp), {meta['truth_rows']} inserted IRs")

    all_calls: list[dict[str, object]] = []
    usage_rows: list[dict[str, object]] = []
    if not args.skip_run:
        for kind, fasta in fasta_paths.items():
            log(f"Running original IRF on {kind}")
            calls, usage = run_original_irf(kind, fasta, args)
            all_calls.extend(calls)
            usage_rows.append(usage)
            log(f"Original IRF {kind}: {len(calls)} scored calls, returncode={usage.get('returncode')}")
            log(f"Running DW-IRF on {kind}")
            calls, usages = run_dwirf(kind, fasta, args)
            all_calls.extend(calls)
            usage_rows.extend(usages)
            log(f"DW-IRF {kind}: {len(calls)} scored calls across {len(usages)} D values")
    else:
        for path in sorted(RUNS.glob("*/*/irf.stdout.txt")):
            background = path.parents[1].name
            all_calls.extend(parse_calls(path, "IRF original", background, "irf_original", args.min_scored_arm))
        for path in sorted(RUNS.glob("*/dwirf/D*/dw_irf.stdout.txt")):
            background = path.parents[2].name
            all_calls.extend(parse_calls(path, "DW-IRF", background, path.parent.name, args.min_scored_arm))
        for path in sorted(RUNS.glob("*/*/run_metadata.json")) + sorted(RUNS.glob("*/dwirf/D*/run_metadata.json")):
            usage_rows.append(json.loads(path.read_text()))

    calls_df = pd.DataFrame(dedup_calls(all_calls))
    calls_df.to_csv(RESULTS / "all_scored_calls.tsv", sep="\t", index=False)
    runtime = summarize_runtime(usage_rows)
    runtime.to_csv(RESULTS / "runtime_summary.tsv", sep="\t", index=False)
    scored, summary = score_recovery(truth_paths, all_calls)
    scored.to_csv(RESULTS / "truth_recovery_by_method.tsv", sep="\t", index=False)
    summary.to_csv(RESULTS / "recovery_summary.tsv", sep="\t", index=False)
    call_burden = summarize_call_burden(scored, all_calls)
    call_burden.to_csv(RESULTS / "call_burden_summary.tsv", sep="\t", index=False)
    (RESULTS / "experiment_metadata.json").write_text(json.dumps(metadata, indent=2, sort_keys=True, default=str) + "\n")
    plot_results(scored, runtime)
    log(f"Wrote results under {RESULTS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
