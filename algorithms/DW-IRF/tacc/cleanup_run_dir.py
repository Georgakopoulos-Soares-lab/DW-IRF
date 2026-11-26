#!/usr/bin/env python3
"""Apply compact-output retention policy to one DW-IRF run directory."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
from pathlib import Path


def truthy(value: str | None) -> bool:
    return str(value or "0").lower() in {"1", "true", "yes", "on"}


def size(path: Path) -> int:
    try:
        return path.stat().st_size
    except OSError:
        return 0


def write_head_tail(path: Path, tail_lines: int, head_lines: int = 1000) -> list[Path]:
    made: list[Path] = []
    if not path.exists() or not path.is_file():
        return made
    lines = path.read_text(errors="replace").splitlines(True)
    head = path.with_suffix(path.suffix + ".head.txt")
    tail = path.with_suffix(path.suffix + ".tail.txt")
    head.write_text("".join(lines[:head_lines]), errors="replace")
    tail.write_text("".join(lines[-tail_lines:]), errors="replace")
    return [head, tail]


def gzip_file(path: Path) -> Path:
    gz = path.with_suffix(path.suffix + ".gz")
    with path.open("rb") as inp, gzip.open(gz, "wb") as out:
        shutil.copyfileobj(inp, out)
    path.unlink()
    return gz


def classify(path: Path) -> str:
    name = path.name
    if name in {"run_metadata.json", "dw_irf_metadata.json", "compact_parse_metadata.json"}:
        return "metadata"
    if name in {"parsed_calls.tsv", "shared_ir_cache_stats.tsv", "parsed_call_count.txt", "compact_parse_mode.txt"}:
        return "compact"
    if name.startswith("dw_irf_alignin_candidates"):
        return "alignin_candidates"
    if name.startswith("dw_irf_alignout_calls"):
        return "alignout_calls"
    if name in {"shared_ir_cache_skips.tsv", "shared_ir_cache_publications.tsv"}:
        return "shared_cache_audit"
    if name == "dw_irf.stdout.txt":
        return "raw_stdout"
    if name.endswith(".dat"):
        return "scanner_dat"
    if name.endswith(".mmap") or "mmap" in name:
        return "mmap"
    if name.endswith(".log") or name.endswith(".out") or name.endswith(".err") or name.startswith("dw_irf.stderr"):
        return "log"
    if name.endswith(".tsv"):
        return "tsv"
    return "other"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True, type=Path)
    parser.add_argument("--success", action="store_true")
    parser.add_argument("--mmap-path", type=Path)
    parser.add_argument("--tail-lines", type=int, default=int(os.environ.get("DW_IRF_LOG_TAIL_LINES", "5000")))
    parser.add_argument("--max-log-mb", type=int, default=int(os.environ.get("DW_IRF_MAX_LOG_MB", "25")))
    parser.add_argument("--gzip-tsv-mb", type=int, default=50)
    args = parser.parse_args()

    keep_bulky = truthy(os.environ.get("DW_IRF_KEEP_BULKY_DIAGNOSTICS"))
    keep_stdout = truthy(os.environ.get("DW_IRF_KEEP_RAW_STDOUT")) or keep_bulky
    keep_alignin = truthy(os.environ.get("DW_IRF_KEEP_ALIGNIN_CANDIDATES")) or keep_bulky
    keep_alignout = truthy(os.environ.get("DW_IRF_KEEP_ALIGNOUT_CALLS")) or keep_bulky
    keep_skip = truthy(os.environ.get("DW_IRF_KEEP_SHARED_CACHE_SKIP_TSV")) or keep_bulky
    keep_pub = truthy(os.environ.get("DW_IRF_KEEP_SHARED_CACHE_PUBLICATION_TSV")) or keep_bulky
    keep_scanner_dat = truthy(os.environ.get("DW_IRF_KEEP_SCANNER_DAT")) or keep_bulky
    keep_full_log_gz = truthy(os.environ.get("DW_IRF_KEEP_FULL_LOG_GZ"))
    keep_mmap = truthy(os.environ.get("DW_IRF_KEEP_MMAP")) if args.success else truthy(os.environ.get("DW_IRF_KEEP_FAILED_MMAP"))

    rows: list[tuple[str, int, str, str]] = []

    def record(path: Path, category: str, action: str) -> None:
        rows.append((str(path), size(path), category, action))

    for path in sorted(args.run_dir.rglob("*")):
        if not path.is_file():
            continue
        category = classify(path)
        action = "kept"
        if category == "raw_stdout" and not keep_stdout:
            if size(path) > 0:
                write_head_tail(path, args.tail_lines)
            path.unlink(missing_ok=True)
            action = "removed"
        elif category == "alignin_candidates" and not keep_alignin:
            path.unlink(missing_ok=True)
            action = "removed"
        elif category == "alignout_calls" and not keep_alignout:
            path.unlink(missing_ok=True)
            action = "removed"
        elif category == "shared_cache_audit":
            if (path.name == "shared_ir_cache_skips.tsv" and not keep_skip) or (
                path.name == "shared_ir_cache_publications.tsv" and not keep_pub
            ):
                path.unlink(missing_ok=True)
                action = "removed"
        elif category == "scanner_dat" and not keep_scanner_dat:
            path.unlink(missing_ok=True)
            action = "removed"
        elif category == "log" and size(path) > args.max_log_mb * 1024 * 1024:
            write_head_tail(path, args.tail_lines)
            if keep_full_log_gz:
                gzip_file(path)
                action = "gzipped_full_log"
            else:
                path.unlink(missing_ok=True)
                action = "head_tail_only"
        elif category == "tsv" and size(path) > args.gzip_tsv_mb * 1024 * 1024:
            gzip_file(path)
            action = "gzipped"
        record(path, category, action)

    if args.mmap_path and args.mmap_path.exists():
        category = "mmap"
        if keep_mmap:
            record(args.mmap_path, category, "kept")
        else:
            mmap_size = size(args.mmap_path)
            args.mmap_path.unlink(missing_ok=True)
            rows.append((str(args.mmap_path), mmap_size, category, "removed"))

    summary = args.run_dir / "disk_usage_summary.tsv"
    with summary.open("w") as out:
        out.write("path\tsize_bytes\tcategory\tkept_or_removed\n")
        for row in rows:
            out.write("\t".join(map(str, row)) + "\n")

    largest = sorted((row for row in rows if row[3] != "removed"), key=lambda x: x[1], reverse=True)[:20]
    (args.run_dir / "largest_files.json").write_text(
        json.dumps(
            [{"path": p, "size_bytes": n, "category": c, "status": a} for p, n, c, a in largest],
            indent=2,
        )
        + "\n"
    )
    for p, n, c, a in largest:
        print(f"{n}\t{c}\t{a}\t{p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
