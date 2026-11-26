#!/usr/bin/env python3
"""Run representative chrY inverted-vs-mirror DW-IRF sweeps and plot compact calls."""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path


DEFAULT_D_VALUES = [10_000, 100_000, 1_000_000, 10_000_000, 30_000_000, 50_000_000]
DEFAULT_IRF_ARGS = ["2", "7", "7", "80", "10", "50", "-d", "-h", "-ngs", "-r0"]
FIELDS_EXTRA = ["repeat_type"]


def run(cmd: list[str], *, env: dict[str, str] | None = None, stdout: Path | None = None) -> None:
    if stdout:
        stdout.parent.mkdir(parents=True, exist_ok=True)
        with stdout.open("w") as handle:
            subprocess.run(cmd, check=True, env=env, stdout=handle, stderr=subprocess.STDOUT)
    else:
        subprocess.run(cmd, check=True, env=env)


def read_json(path: Path) -> dict[str, object]:
    try:
        return json.loads(path.read_text())
    except Exception:
        return {}


def count_rows(path: Path) -> int:
    if not path.exists():
        return 0
    with path.open() as handle:
        return max(0, sum(1 for _ in handle) - 1)


def run_one(
    repo: Path,
    out_root: Path,
    fasta: Path,
    chrom: str,
    repeat_type: str,
    d_value: int,
    w: int,
    interval_size: int,
    tuple_index: int,
    min_arm: int,
) -> dict[str, object]:
    run_dir = out_root / repeat_type / f"D{d_value}_W{w}"
    run_dir.mkdir(parents=True, exist_ok=True)
    parsed = run_dir / "parsed_calls.tsv"
    meta = run_dir / "run_metadata.json"
    if parsed.exists() and meta.exists():
        metadata = read_json(meta)
        return {
            "repeat_type": repeat_type,
            "D": d_value,
            "run_dir": str(run_dir),
            "status": "skipped_existing",
            "runtime_seconds": metadata.get("runtime_seconds", ""),
            "parsed_calls": count_rows(parsed),
        }

    mmap_path = run_dir / "mmap_cache" / f"{repeat_type}_D{d_value}.mmap"
    mmap_path.parent.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.update(
        {
            "DW_IRF_MIN_REPORT_ARM": str(min_arm),
            "DW_IRF_POST_ALIGNOUT_CONTAINMENT": "1",
            "DW_IRF_CACHE_POST_ALIGNOUT_DUP_REJECTIONS": "1",
            "DW_IRF_POST_ALIGNOUT_DUP_CACHE_RADIUS": "1200",
            "DW_IRF_DUP_REJECTION_CACHE_RADIUS": "1200",
            "DW_IRF_ADAPTIVE_PREALIGN_CHAIN_FILTER": "1",
            "DW_IRF_VERBOSE_SHARED_CACHE_AUDIT": "0",
            "DW_IRF_KEEP_ALIGNIN_CANDIDATES": "0",
            "DW_IRF_KEEP_ALIGNOUT_CALLS": "0",
            "DW_IRF_KEEP_RAW_STDOUT": "0",
            "DW_IRF_KEEP_BULKY_DIAGNOSTICS": "0",
            "DW_IRF_KEEP_MMAP": "0",
            "DW_IRF_KEEP_FAILED_MMAP": "0",
        }
    )
    irf_args = DEFAULT_IRF_ARGS[:]
    if repeat_type == "mirror":
        irf_args.append("-mr")
    cmd = [
        sys.executable,
        str(repo / "algorithms/DW-IRF/run_dw_irf.py"),
        "--fasta",
        str(fasta),
        "--D",
        str(d_value),
        "--W",
        str(w),
        "--interval-size",
        str(interval_size),
        "--tuple-index",
        str(tuple_index),
        "--out-dir",
        str(run_dir),
        "--no-build",
        "--shared-ir-cache",
        "shared",
        "--shared-ir-cache-mmap-path",
        str(mmap_path),
        "--shared-ir-cache-mmap-capacity",
        "500000",
        "--no-shared-ir-cache-audit-logs",
        "--",
        *irf_args,
    ]
    start = time.time()
    proc = subprocess.run(cmd, cwd=repo, env=env, check=False)
    runtime = time.time() - start
    compact_cmd = [
        sys.executable,
        str(repo / "algorithms/DW-IRF/tacc/compact_parse_run.py"),
        "--run-dir",
        str(run_dir),
        "--D",
        str(d_value),
        "--W",
        str(w),
        "--interval-size",
        str(interval_size),
        "--chrom",
        chrom,
        "--delete-bulky",
    ]
    cleanup_cmd = [
        sys.executable,
        str(repo / "algorithms/DW-IRF/tacc/cleanup_run_dir.py"),
        "--run-dir",
        str(run_dir),
        "--mmap-path",
        str(mmap_path),
    ]
    if proc.returncode == 0:
        cleanup_cmd.append("--success")
    subprocess.run(compact_cmd, cwd=repo, env=env, check=False)
    subprocess.run(cleanup_cmd, cwd=repo, env=env, check=False)
    metadata = read_json(run_dir / "dw_irf_metadata.json")
    run_meta = {
        "repeat_type": repeat_type,
        "D": d_value,
        "W": w,
        "interval_size": interval_size,
        "tuple_index": tuple_index,
        "run_dir": str(run_dir),
        "status": "ok" if proc.returncode == 0 else "failed",
        "returncode": proc.returncode,
        "runtime_seconds": metadata.get("runtime_seconds", runtime),
        "parsed_calls": count_rows(parsed),
        "mmap_path": str(mmap_path),
    }
    meta.write_text(json.dumps(run_meta, indent=2, sort_keys=True) + "\n")
    return run_meta


def combine_calls(out_root: Path, repeat_type: str, d_values: list[int], w: int) -> Path:
    out_path = out_root / f"{repeat_type}_combined_calls.tsv"
    wrote_header = False
    with out_path.open("w", newline="") as out:
        writer: csv.DictWriter[str] | None = None
        for d_value in d_values:
            path = out_root / repeat_type / f"D{d_value}_W{w}" / "parsed_calls.tsv"
            if not path.exists():
                continue
            with path.open(newline="") as inp:
                reader = csv.DictReader(inp, delimiter="\t")
                if reader.fieldnames is None:
                    continue
                fields = FIELDS_EXTRA + reader.fieldnames
                if writer is None:
                    writer = csv.DictWriter(out, delimiter="\t", fieldnames=fields, lineterminator="\n")
                if not wrote_header:
                    writer.writeheader()
                    wrote_header = True
                for row in reader:
                    row = dict(row)
                    row["repeat_type"] = repeat_type
                    writer.writerow(row)
    return out_path


def as_float(value: str | None) -> float | None:
    if value in (None, "", "NA"):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def read_values(path: Path) -> tuple[list[float], list[float]]:
    arms: list[float] = []
    spacers: list[float] = []
    if not path.exists():
        return arms, spacers
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            arm = as_float(row.get("mean_arm_len") or row.get("min_arm_len"))
            spacer = as_float(row.get("spacer_len"))
            if arm is not None:
                arms.append(arm)
            if spacer is not None:
                spacers.append(spacer)
    return arms, spacers


def plot_outputs(out_root: Path, combined: dict[str, Path]) -> None:
    try:
        import matplotlib
    except ModuleNotFoundError:
        plot_outputs_r(out_root, combined)
        return

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plots = out_root / "plots"
    plots.mkdir(parents=True, exist_ok=True)

    def save_empty(repeat_type: str, suffix: str, title: str, xlabel: str, ylabel: str) -> None:
        fig, ax = plt.subplots(figsize=(8, 5), facecolor="white")
        ax.set_facecolor("white")
        ax.text(0.5, 0.5, "No calls", ha="center", va="center", transform=ax.transAxes, fontsize=14)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        fig.tight_layout()
        fig.savefig(plots / f"{repeat_type}_{suffix}.png", dpi=180)
        plt.close(fig)

    for repeat_type, path in combined.items():
        arms, spacers = read_values(path)
        if not arms:
            save_empty(
                repeat_type,
                "arm_length_histogram",
                f"{repeat_type.title()} repeats: arm length",
                "Mean arm length (bp)",
                "Repeat count",
            )
            save_empty(
                repeat_type,
                "spacer_length_histogram",
                f"{repeat_type.title()} repeats: spacer length",
                "Spacer length (bp)",
                "Repeat count",
            )
            save_empty(
                repeat_type,
                "arm_vs_spacer_dotplot",
                f"{repeat_type.title()} repeats: arm length vs spacer",
                "Spacer length (bp)",
                "Mean arm length (bp)",
            )
            continue
        plt.style.use("default")
        fig, ax = plt.subplots(figsize=(8, 5), facecolor="white")
        ax.set_facecolor("white")
        ax.hist(arms, bins=60, log=True, color="#3b82f6", edgecolor="black", linewidth=0.35)
        ax.set_xlabel("Mean arm length (bp)")
        ax.set_ylabel("Repeat count (log)")
        ax.set_title(f"{repeat_type.title()} repeats: arm length")
        fig.tight_layout()
        fig.savefig(plots / f"{repeat_type}_arm_length_histogram.png", dpi=180)
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(8, 5), facecolor="white")
        ax.set_facecolor("white")
        ax.hist(spacers, bins=60, log=True, color="#10b981", edgecolor="black", linewidth=0.35)
        ax.set_xlabel("Spacer length (bp)")
        ax.set_ylabel("Repeat count (log)")
        ax.set_title(f"{repeat_type.title()} repeats: spacer length")
        fig.tight_layout()
        fig.savefig(plots / f"{repeat_type}_spacer_length_histogram.png", dpi=180)
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(7, 6), facecolor="white")
        ax.set_facecolor("white")
        step = max(1, len(arms) // 200_000)
        ax.scatter(spacers[::step], arms[::step], s=4, alpha=0.35, color="#6366f1")
        ax.set_xscale("symlog", linthresh=10_000)
        ax.set_yscale("log")
        ax.set_xlabel("Spacer length (bp)")
        ax.set_ylabel("Mean arm length (bp)")
        ax.set_title(f"{repeat_type.title()} repeats: arm length vs spacer")
        fig.tight_layout()
        fig.savefig(plots / f"{repeat_type}_arm_vs_spacer_dotplot.png", dpi=180)
        plt.close(fig)


def plot_outputs_r(out_root: Path, combined: dict[str, Path]) -> None:
    plots = out_root / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    r_script = plots / "_plot_mirror_vs_inverted.R"
    r_script.write_text(
        r'''
args <- commandArgs(trailingOnly=TRUE)
out_dir <- args[[1]]
items <- args[-1]

read_values <- function(path) {
  if (!file.exists(path)) {
    return(data.frame(mean_arm_len=numeric(0), spacer_len=numeric(0)))
  }
  tab <- tryCatch(read.delim(path, sep="\t", header=TRUE, stringsAsFactors=FALSE), error=function(e) NULL)
  if (is.null(tab) || nrow(tab) == 0) {
    return(data.frame(mean_arm_len=numeric(0), spacer_len=numeric(0)))
  }
  arm <- suppressWarnings(as.numeric(if ("mean_arm_len" %in% names(tab)) tab$mean_arm_len else tab$min_arm_len))
  spacer <- suppressWarnings(as.numeric(tab$spacer_len))
  data.frame(mean_arm_len=arm[!is.na(arm)], spacer_len=spacer[!is.na(spacer)])
}

empty_plot <- function(path, title, xlab, ylab) {
  png(path, width=1440, height=900, res=180, bg="white")
  par(bg="white")
  plot.new()
  title(main=title, xlab=xlab, ylab=ylab)
  text(0.5, 0.5, "No calls", cex=1.4)
  dev.off()
}

for (i in seq(1, length(items), by=2)) {
  repeat_type <- items[[i]]
  path <- items[[i + 1]]
  vals <- read_values(path)
  arms <- vals$mean_arm_len
  spacers <- vals$spacer_len
  title_prefix <- paste0(toupper(substr(repeat_type, 1, 1)), substr(repeat_type, 2, nchar(repeat_type)), " repeats")

  arm_png <- file.path(out_dir, paste0(repeat_type, "_arm_length_histogram.png"))
  spacer_png <- file.path(out_dir, paste0(repeat_type, "_spacer_length_histogram.png"))
  dot_png <- file.path(out_dir, paste0(repeat_type, "_arm_vs_spacer_dotplot.png"))

  if (length(arms) == 0) {
    empty_plot(arm_png, paste0(title_prefix, ": arm length"), "Mean arm length (bp)", "Repeat count")
    empty_plot(spacer_png, paste0(title_prefix, ": spacer length"), "Spacer length (bp)", "Repeat count")
    empty_plot(dot_png, paste0(title_prefix, ": arm length vs spacer"), "Spacer length (bp)", "Mean arm length (bp)")
    next
  }

  png(arm_png, width=1440, height=900, res=180, bg="white")
  par(bg="white")
  hist(log10(pmax(arms, 1)), breaks=60, col="#3b82f6", border="black",
       main=paste0(title_prefix, ": arm length"), xlab="log10(mean arm length bp)", ylab="Repeat count")
  dev.off()

  png(spacer_png, width=1440, height=900, res=180, bg="white")
  par(bg="white")
  hist(log10(pmax(spacers + 1, 1)), breaks=60, col="#10b981", border="black",
       main=paste0(title_prefix, ": spacer length"), xlab="log10(spacer length + 1 bp)", ylab="Repeat count")
  dev.off()

  png(dot_png, width=1260, height=1080, res=180, bg="white")
  par(bg="white")
  plot(pmax(spacers + 1, 1), pmax(arms, 1), log="xy", pch=16, cex=0.45, col=rgb(0.39,0.40,0.95,0.35),
       main=paste0(title_prefix, ": arm length vs spacer"), xlab="Spacer length + 1 (bp)", ylab="Mean arm length (bp)")
  grid()
  dev.off()
}
'''.lstrip()
    )
    cmd = ["Rscript", str(r_script), str(plots)]
    for repeat_type, path in combined.items():
        cmd.extend([repeat_type, str(path)])
    subprocess.run(cmd, check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, default=Path("data/t2t_hs1/chrY.hs1.fa"))
    parser.add_argument("--chrom", default="chrY")
    parser.add_argument("--d-values", default=",".join(str(x) for x in DEFAULT_D_VALUES))
    parser.add_argument("--W", type=int, default=1200)
    parser.add_argument("--interval-size", type=int, default=1200)
    parser.add_argument("--tuple-index", type=int, default=3)
    parser.add_argument("--min-arm", type=int, default=1000)
    args = parser.parse_args()

    repo = args.repo.resolve()
    out_root = args.out_root.resolve()
    fasta = (repo / args.fasta).resolve() if not args.fasta.is_absolute() else args.fasta
    d_values = [int(x) for x in args.d_values.replace(" ", "").split(",") if x]
    out_root.mkdir(parents=True, exist_ok=True)

    run(["make", "-C", str(repo / "algorithms/DW-IRF/full_source"), "dw_irf"])
    rows: list[dict[str, object]] = []
    for repeat_type in ("inverted", "mirror"):
        for d_value in d_values:
            print(f"RUN {repeat_type} D={d_value}", flush=True)
            rows.append(
                run_one(
                    repo,
                    out_root,
                    fasta,
                    args.chrom,
                    repeat_type,
                    d_value,
                    args.W,
                    args.interval_size,
                    args.tuple_index,
                    args.min_arm,
                )
            )

    summary = out_root / "representative_run_summary.tsv"
    fields = ["repeat_type", "D", "status", "returncode", "runtime_seconds", "parsed_calls", "run_dir", "mmap_path"]
    with summary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    combined = {repeat_type: combine_calls(out_root, repeat_type, d_values, args.W) for repeat_type in ("inverted", "mirror")}
    plot_outputs(out_root, combined)
    (out_root / "experiment_metadata.json").write_text(
        json.dumps(
            {
                "chrom": args.chrom,
                "fasta": str(fasta),
                "d_values": d_values,
                "W": args.W,
                "interval_size": args.interval_size,
                "tuple_index": args.tuple_index,
                "min_arm": args.min_arm,
                "summary_tsv": str(summary),
                "combined_calls": {k: str(v) for k, v in combined.items()},
                "plots_dir": str(out_root / "plots"),
                "mirror_option": "-mr",
                "cache_note": "Each repeat_type/D run uses a distinct mmap file; no cross-D mmap is shared.",
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    print(f"summary={summary}")
    print(f"plots={out_root / 'plots'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
