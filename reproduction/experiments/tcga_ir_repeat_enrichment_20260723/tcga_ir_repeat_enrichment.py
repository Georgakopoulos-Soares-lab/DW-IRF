#!/usr/bin/env python3
"""TCGA mutation, inverted-repeat, and repeat-region enrichment analysis.

Coordinate plan:
- DW-IRF arms and T2T RepeatMasker are analyzed natively on hs1/T2T.
- TCGA combined variants are hg38 ANNOVAR outputs. Mutation overlap analysis
  can use either native hg38 DW-IRF arms or the legacy tiled hs1-to-hg38
  liftover arm union.

Analyses:
- TCGA mutations vs lifted IR arms.
- IR arms vs hs1/T2T RepeatMasker classes/families.

This intentionally does not test TCGA mutations against repeat annotations.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tarfile
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
KNOWN_REPEAT_CLASSES = {
    "SINE",
    "LINE",
    "LTR",
    "DNA",
    "Simple_repeat",
    "Low_complexity",
    "Satellite",
    "RNA",
    "rRNA",
    "snRNA",
    "srpRNA",
    "tRNA",
    "scRNA",
    "RC",
    "Unknown",
    "Other",
    "Retroposon",
}


def log(msg: str) -> None:
    print(f"[tcga_ir_repeat] {msg}", file=sys.stderr, flush=True)


def chrom_key(chrom: str) -> tuple[int, str]:
    return (CHROMS.index(chrom), chrom) if chrom in CHROMS else (len(CHROMS), chrom)


def run(cmd: list[str], cwd: Path | None = None) -> None:
    log("RUN " + " ".join(cmd))
    subprocess.run(cmd, cwd=str(cwd) if cwd else None, check=True)


def read_sizes(path: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with path.open() as fh:
        for line in fh:
            if not line.strip():
                continue
            chrom, size = line.rstrip("\n").split("\t")[:2]
            if chrom in CHROMS:
                sizes[chrom] = int(size)
    missing = [c for c in CHROMS if c not in sizes]
    if missing:
        raise ValueError(f"Missing chrom sizes for {missing}")
    return {c: sizes[c] for c in CHROMS}


def merge_intervals(intervals: Iterable[tuple[int, int]], chrom_size: int | None = None) -> list[tuple[int, int]]:
    clean = []
    for start, end in intervals:
        if chrom_size is not None:
            start = max(0, min(int(start), chrom_size))
            end = max(0, min(int(end), chrom_size))
        if end > start:
            clean.append((int(start), int(end)))
    if not clean:
        return []
    clean.sort()
    out = []
    cur_s, cur_e = clean[0]
    for start, end in clean[1:]:
        if start <= cur_e:
            cur_e = max(cur_e, end)
        else:
            out.append((cur_s, cur_e))
            cur_s, cur_e = start, end
    out.append((cur_s, cur_e))
    return out


def total_bp(intervals_by_chrom: dict[str, list[tuple[int, int]]]) -> int:
    return sum(end - start for intervals in intervals_by_chrom.values() for start, end in intervals)


def intersect_bp(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> int:
    i = j = bp = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][1], b[j][1])
        if e > s:
            bp += e - s
        if a[i][1] <= b[j][1]:
            i += 1
        else:
            j += 1
    return bp


def intersect_map(a: dict[str, list[tuple[int, int]]], b: dict[str, list[tuple[int, int]]]) -> dict[str, list[tuple[int, int]]]:
    out: dict[str, list[tuple[int, int]]] = {}
    for chrom in CHROMS:
        pieces = []
        i = j = 0
        aa = a.get(chrom, [])
        bb = b.get(chrom, [])
        while i < len(aa) and j < len(bb):
            s = max(aa[i][0], bb[j][0])
            e = min(aa[i][1], bb[j][1])
            if e > s:
                pieces.append((s, e))
            if aa[i][1] <= bb[j][1]:
                i += 1
            else:
                j += 1
        out[chrom] = merge_intervals(pieces)
    return out


def read_bed(path: Path, sizes: dict[str, int]) -> dict[str, list[tuple[int, int]]]:
    by: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with path.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chrom = f[0] if f[0].startswith("chr") else "chr" + f[0]
            if chrom not in sizes:
                continue
            by[chrom].append((int(float(f[1])), int(float(f[2]))))
    return {chrom: merge_intervals(by.get(chrom, []), size) for chrom, size in sizes.items()}


def read_hg38_ir_archive(path: Path, sizes: dict[str, int]) -> dict[str, list[tuple[int, int]]]:
    by: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with tarfile.open(path, "r:gz") as tar:
        members = {member.name: member for member in tar.getmembers()}
        for chrom in CHROMS:
            table_name = f"dup_cache_only/{chrom}/tables/all_arm1000_contained_filtered_compact.tsv"
            member = members.get(table_name)
            if member is None:
                raise FileNotFoundError(f"{table_name} not found in {path}")
            handle = tar.extractfile(member)
            if handle is None:
                raise FileNotFoundError(f"Could not open {table_name} in {path}")
            with io.TextIOWrapper(handle, encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                required = {"left_start", "left_end", "right_start", "right_end"}
                if reader.fieldnames is None or not required.issubset(reader.fieldnames):
                    raise ValueError(f"{table_name} missing required IR coordinate columns")
                for row in reader:
                    by[chrom].append((int(row["left_start"]) - 1, int(row["left_end"])))
                    by[chrom].append((int(row["right_start"]) - 1, int(row["right_end"])))
    return {chrom: merge_intervals(by.get(chrom, []), size) for chrom, size in sizes.items()}


def write_bed(path: Path, intervals: dict[str, list[tuple[int, int]]], name: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as out:
        for chrom in CHROMS:
            for start, end in intervals.get(chrom, []):
                out.write(f"{chrom}\t{start}\t{end}\t{name}\n")


def tile_bed(in_bed: Path, out_bed: Path, tile_bp: int) -> None:
    with in_bed.open() as inp, out_bed.open("w") as out:
        i = 0
        for line in inp:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, s, e = line.rstrip("\n").split("\t")[:3]
            start, end = int(s), int(e)
            pos = start
            while pos < end:
                tile_end = min(pos + tile_bp, end)
                out.write(f"{chrom}\t{pos}\t{tile_end}\tir_tile_{i}\n")
                i += 1
                pos = tile_end


def download(url: str, out_path: Path) -> None:
    if out_path.exists() and out_path.stat().st_size > 0:
        return
    out_path.parent.mkdir(parents=True, exist_ok=True)
    run(["curl", "-L", "-k", "-o", str(out_path), url])


def detect_repeat_fields(fields: list[str]) -> tuple[str, int, int, str, str, str] | None:
    if fields[0].startswith("chr"):
        chrom = fields[0]
        try:
            start, end = int(fields[1]), int(fields[2])
        except Exception:
            return None
        class_i = None
        for i, value in enumerate(fields[3:], start=3):
            if value in KNOWN_REPEAT_CLASSES or value.rstrip("?") in KNOWN_REPEAT_CLASSES:
                class_i = i
                break
        if class_i is None:
            return None
        rep_class = fields[class_i]
        rep_family = fields[class_i + 1] if class_i + 1 < len(fields) else "unknown_family"
        rep_name = fields[class_i - 1] if class_i - 1 >= 3 else fields[3]
        return chrom, start, end, rep_name, rep_class, rep_family
    try:
        chrom = fields[5]
        start, end = int(fields[6]), int(fields[7])
        return chrom, start, end, fields[10], fields[11], fields[12]
    except Exception:
        return None


def parse_repeatmasker(path: Path, sizes: dict[str, int], out_dir: Path, prefix: str, top_families: int) -> dict[str, Path]:
    opener = gzip.open if path.suffix == ".gz" else open
    by_any: dict[str, list[tuple[int, int]]] = defaultdict(list)
    by_class: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    by_family: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    raw_rows = used_rows = 0
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            raw_rows += 1
            fields = line.rstrip("\n").split("\t")
            parsed = detect_repeat_fields(fields)
            if parsed is None:
                continue
            chrom, start, end, rep_name, rep_class, rep_family = parsed
            chrom = chrom if chrom.startswith("chr") else "chr" + chrom
            if chrom not in sizes:
                continue
            rep_class = rep_class.replace("/", "_").replace("?", "")
            rep_family = rep_family.replace("/", "_").replace("?", "")
            if end <= start:
                continue
            used_rows += 1
            by_any[chrom].append((start, end))
            by_class[rep_class][chrom].append((start, end))
            by_family[f"{rep_class}__{rep_family}"][chrom].append((start, end))

    paths: dict[str, Path] = {}
    any_map = {chrom: merge_intervals(by_any.get(chrom, []), size) for chrom, size in sizes.items()}
    paths["repeat_any"] = out_dir / f"{prefix}.repeat_any.bed"
    write_bed(paths["repeat_any"], any_map, "repeat_any")

    class_rows = []
    for rep_class, chrom_map in by_class.items():
        merged = {chrom: merge_intervals(chrom_map.get(chrom, []), size) for chrom, size in sizes.items()}
        bp = total_bp(merged)
        class_rows.append((rep_class, bp, merged))
    class_rows.sort(key=lambda x: x[1], reverse=True)
    for rep_class, _bp, merged in class_rows:
        key = "class_" + rep_class
        paths[key] = out_dir / f"{prefix}.{key}.bed"
        write_bed(paths[key], merged, key)

    family_rows = []
    for family, chrom_map in by_family.items():
        merged = {chrom: merge_intervals(chrom_map.get(chrom, []), size) for chrom, size in sizes.items()}
        family_rows.append((family, total_bp(merged), merged))
    family_rows.sort(key=lambda x: x[1], reverse=True)
    for family, _bp, merged in family_rows[:top_families]:
        key = "family_" + family
        safe = key.replace(" ", "_").replace("(", "").replace(")", "")
        paths[key] = out_dir / f"{prefix}.{safe}.bed"
        write_bed(paths[key], merged, key)

    with (out_dir / f"{prefix}.repeatmasker_parse_summary.json").open("w") as out:
        json.dump(
            {
                "raw_rows": raw_rows,
                "used_rows": used_rows,
                "classes": len(class_rows),
                "families_total": len(family_rows),
                "families_written": min(top_families, len(family_rows)),
            },
            out,
            indent=2,
        )
    return paths


def load_annotation_dir(manifest: Path, sizes: dict[str, int]) -> dict[str, dict[str, list[tuple[int, int]]]]:
    anns = {}
    with manifest.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            path = Path(row["path"])
            if not path.exists():
                fallback = manifest.parent / "annotations" / path.name
                if fallback.exists():
                    path = fallback
            anns[row["annotation"]] = read_bed(path, sizes)
    return anns


def write_manifest(paths: dict[str, Path], manifest: Path) -> None:
    with manifest.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=["annotation", "path"], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for name, path in sorted(paths.items()):
            writer.writerow({"annotation": name, "path": path})


def enrichment_for_target(
    target: dict[str, list[tuple[int, int]]],
    annotations: dict[str, dict[str, list[tuple[int, int]]]],
    sizes: dict[str, int],
    label: str,
) -> list[dict[str, object]]:
    target_bp = total_bp(target)
    genome_bp = sum(sizes.values())
    rows = []
    for ann, intervals in annotations.items():
        ann_bp = total_bp(intervals)
        ov = sum(intersect_bp(target.get(chrom, []), intervals.get(chrom, [])) for chrom in CHROMS)
        obs = ov / target_bp if target_bp else math.nan
        exp = ann_bp / genome_bp if genome_bp else math.nan
        fold = obs / exp if exp and obs == obs else math.nan
        rows.append(
            {
                "analysis": label,
                "annotation": ann,
                "annotation_bp": ann_bp,
                "genome_bp": genome_bp,
                "target_bp": target_bp,
                "target_bp_in_annotation": ov,
                "observed_fraction": obs,
                "expected_fraction": exp,
                "fold_enrichment": fold,
                "log2_enrichment": math.log2(fold) if fold and fold > 0 else math.nan,
            }
        )
    return rows


def circular_shift(intervals: dict[str, list[tuple[int, int]]], sizes: dict[str, int], rng: random.Random):
    shifted = {}
    for chrom in CHROMS:
        size = sizes[chrom]
        shift = rng.randrange(size)
        pieces = []
        for start, end in intervals.get(chrom, []):
            length = end - start
            ns = (start + shift) % size
            ne = ns + length
            if ne <= size:
                pieces.append((ns, ne))
            else:
                pieces.append((ns, size))
                pieces.append((0, ne - size))
        shifted[chrom] = merge_intervals(pieces, size)
    return shifted


def add_ir_repeat_permutations(rows: list[dict[str, object]], ir: dict[str, list[tuple[int, int]]], annotations, sizes, n: int, seed: int):
    if n <= 0:
        return rows, []
    try:
        import numpy as np
    except ImportError:
        np = None
    if np is not None:
        return add_ir_repeat_permutations_numpy(rows, ir, annotations, sizes, n, seed, np)
    rng = random.Random(seed)
    obs = {r["annotation"]: float(r["log2_enrichment"]) for r in rows if r["log2_enrichment"] == r["log2_enrichment"]}
    nulls: dict[str, list[float]] = {ann: [] for ann in annotations}
    for i in range(1, n + 1):
        shifted = circular_shift(ir, sizes, rng)
        for r in enrichment_for_target(shifted, annotations, sizes, "ir_vs_repeat_null"):
            val = float(r["log2_enrichment"])
            if val == val:
                nulls[r["annotation"]].append(val)
        if i == 1 or i % 100 == 0 or i == n:
            log(f"IR-repeat permutation {i}/{n}")
    summary = []
    for ann, vals in nulls.items():
        vals = sorted(vals)
        if not vals:
            continue
        ob = obs.get(ann, math.nan)
        mid = vals[len(vals) // 2]
        p_enr = (1 + sum(v >= ob for v in vals)) / (len(vals) + 1) if ob == ob else math.nan
        p_dep = (1 + sum(v <= ob for v in vals)) / (len(vals) + 1) if ob == ob else math.nan
        summary.append(
            {
                "annotation": ann,
                "observed_log2_enrichment": ob,
                "null_mean_log2_enrichment": sum(vals) / len(vals),
                "null_median_log2_enrichment": mid,
                "null_p025_log2_enrichment": vals[int(0.025 * (len(vals) - 1))],
                "null_p975_log2_enrichment": vals[int(0.975 * (len(vals) - 1))],
                "empirical_p_two_sided": (1 + sum(abs(v - mid) >= abs(ob - mid) for v in vals)) / (len(vals) + 1) if ob == ob else math.nan,
                "empirical_p_enriched": p_enr,
                "empirical_p_depleted": p_dep,
            }
        )
    return rows, summary


def make_np_interval_index(intervals_by_chrom, np):
    index = {}
    for chrom in CHROMS:
        arr = np.array(intervals_by_chrom.get(chrom, []), dtype=np.int64)
        if arr.size == 0:
            starts = np.array([], dtype=np.int64)
            ends = np.array([], dtype=np.int64)
        else:
            starts = arr[:, 0]
            ends = arr[:, 1]
        lengths = ends - starts
        prefix = np.concatenate(([0], np.cumsum(lengths, dtype=np.int64)))
        index[chrom] = (starts, ends, prefix)
    return index


def np_overlap_bp(query_starts, query_ends, ann_starts, ann_ends, ann_prefix, np) -> int:
    if query_starts.size == 0 or ann_starts.size == 0:
        return 0
    first = np.searchsorted(ann_ends, query_starts, side="right")
    last = np.searchsorted(ann_starts, query_ends, side="left") - 1
    mask = (first <= last) & (first < ann_starts.size) & (last >= 0)
    if not np.any(mask):
        return 0
    qs = query_starts[mask]
    qe = query_ends[mask]
    first = first[mask]
    last = last[mask]
    same = first == last
    total = 0
    if np.any(same):
        f = first[same]
        total += int(np.maximum(0, np.minimum(qe[same], ann_ends[f]) - np.maximum(qs[same], ann_starts[f])).sum())
    multi = ~same
    if np.any(multi):
        f = first[multi]
        l = last[multi]
        total += int(np.maximum(0, ann_ends[f] - np.maximum(qs[multi], ann_starts[f])).sum())
        total += int(np.maximum(0, np.minimum(qe[multi], ann_ends[l]) - ann_starts[l]).sum())
        has_middle = l > f + 1
        if np.any(has_middle):
            total += int((ann_prefix[l[has_middle]] - ann_prefix[f[has_middle] + 1]).sum())
    return total


def shifted_np_queries(ir_index, sizes: dict[str, int], rng: random.Random, np):
    queries = {}
    for chrom in CHROMS:
        starts, ends, _prefix = ir_index[chrom]
        if starts.size == 0:
            queries[chrom] = (starts, ends)
            continue
        size = sizes[chrom]
        shift = rng.randrange(size)
        lengths = ends - starts
        shifted_starts = (starts + shift) % size
        shifted_ends = shifted_starts + lengths
        keep = shifted_ends <= size
        q_starts = [shifted_starts[keep]]
        q_ends = [shifted_ends[keep]]
        wrap = ~keep
        if np.any(wrap):
            q_starts.extend([shifted_starts[wrap], np.zeros(int(np.count_nonzero(wrap)), dtype=np.int64)])
            q_ends.extend([np.full(int(np.count_nonzero(wrap)), size, dtype=np.int64), shifted_ends[wrap] - size])
        qs = np.concatenate(q_starts)
        qe = np.concatenate(q_ends)
        order = np.lexsort((qe, qs))
        queries[chrom] = (qs[order], qe[order])
    return queries


def add_ir_repeat_permutations_numpy(rows, ir, annotations, sizes, n: int, seed: int, np):
    rng = random.Random(seed)
    obs = {r["annotation"]: float(r["log2_enrichment"]) for r in rows if r["log2_enrichment"] == r["log2_enrichment"]}
    target_bp = total_bp(ir)
    genome_bp = sum(sizes.values())
    ir_index = make_np_interval_index(ir, np)
    ann_indices = {ann: make_np_interval_index(intervals, np) for ann, intervals in annotations.items()}
    ann_bp = {ann: total_bp(intervals) for ann, intervals in annotations.items()}
    nulls: dict[str, list[float]] = {ann: [] for ann in annotations}
    for i in range(1, n + 1):
        shifted = shifted_np_queries(ir_index, sizes, rng, np)
        for ann, ann_index in ann_indices.items():
            ov = 0
            for chrom in CHROMS:
                qs, qe = shifted[chrom]
                ann_s, ann_e, ann_prefix = ann_index[chrom]
                ov += np_overlap_bp(qs, qe, ann_s, ann_e, ann_prefix, np)
            obs_frac = ov / target_bp if target_bp else math.nan
            exp_frac = ann_bp[ann] / genome_bp if genome_bp else math.nan
            fold = obs_frac / exp_frac if exp_frac and obs_frac == obs_frac else math.nan
            if fold and fold > 0:
                nulls[ann].append(math.log2(fold))
        if i == 1 or i % 100 == 0 or i == n:
            log(f"IR-repeat permutation {i}/{n}")
    summary = []
    for ann, vals in nulls.items():
        vals = sorted(vals)
        if not vals:
            continue
        ob = obs.get(ann, math.nan)
        mid = vals[len(vals) // 2]
        summary.append(
            {
                "annotation": ann,
                "observed_log2_enrichment": ob,
                "null_mean_log2_enrichment": sum(vals) / len(vals),
                "null_median_log2_enrichment": mid,
                "null_p025_log2_enrichment": vals[int(0.025 * (len(vals) - 1))],
                "null_p975_log2_enrichment": vals[int(0.975 * (len(vals) - 1))],
                "empirical_p_two_sided": (1 + sum(abs(v - mid) >= abs(ob - mid) for v in vals)) / (len(vals) + 1) if ob == ob else math.nan,
                "empirical_p_enriched": (1 + sum(v >= ob for v in vals)) / (len(vals) + 1) if ob == ob else math.nan,
                "empirical_p_depleted": (1 + sum(v <= ob for v in vals)) / (len(vals) + 1) if ob == ob else math.nan,
            }
        )
    return rows, summary


def build_index(intervals: dict[str, list[tuple[int, int]]]):
    return {c: ([s for s, _ in intervals.get(c, [])], [e for _, e in intervals.get(c, [])]) for c in CHROMS}


def overlaps(index, chrom: str, start: int, end: int) -> bool:
    starts, ends = index.get(chrom, ([], []))
    i = bisect_right(starts, end - 1) - 1
    return i >= 0 and ends[i] > start


def parse_mutation(mut: str):
    chrom, span, _ref_alt = None, None, None
    try:
        chrom_raw, span, ref, alt = mut.split(":", 3)
        start_s, end_s = span.split("-", 1)
        chrom = chrom_raw if chrom_raw.startswith("chr") else "chr" + chrom_raw
        start = int(start_s) - 1
        end = int(end_s)
        if end <= start:
            end = start + 1
        return chrom, start, end
    except Exception:
        return None


def process_mutation_shard(args: argparse.Namespace) -> None:
    sizes = read_sizes(args.hg38_sizes)
    annotations = load_annotation_dir(args.hg38_annotation_manifest, sizes)
    indices = {name: build_index(intervals) for name, intervals in annotations.items()}
    tcga_dir = Path(args.tcga_dir)
    log(f"TCGA dir: {tcga_dir} exists={tcga_dir.exists()} is_dir={tcga_dir.is_dir()}")
    files = sorted(tcga_dir.glob("*.tsv"))
    if args.max_files:
        files = files[: args.max_files]
    source_file_count = len(files)
    if source_file_count == 0:
        raise FileNotFoundError(f"No TCGA TSV files found in {tcga_dir}")
    files = [p for i, p in enumerate(files) if i % args.shard_count == args.shard_index]
    log(f"Shard {args.shard_index}/{args.shard_count}: processing {len(files)} of {source_file_count} source files")

    total = 0
    bad = 0
    by_ann = Counter()
    by_cancer_total = Counter()
    by_cancer_ann = Counter()
    bin_size = args.bin_size
    bin_counts = Counter()

    for file_i, path in enumerate(files, start=1):
        with path.open() as fh:
            header = fh.readline().rstrip("\n").split("\t")
            try:
                mi = header.index("mutation")
                ci = header.index("cancer")
            except ValueError:
                raise ValueError(f"Missing mutation/cancer header in {path}")
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) <= max(mi, ci):
                    bad += 1
                    continue
                parsed = parse_mutation(parts[mi])
                if parsed is None:
                    bad += 1
                    continue
                chrom, start, end = parsed
                if chrom not in sizes:
                    continue
                total += 1
                cancer = parts[ci]
                by_cancer_total[cancer] += 1
                mid = (start + end) // 2
                bin_counts[(chrom, mid // bin_size)] += 1
                for ann, idx in indices.items():
                    if overlaps(idx, chrom, start, end):
                        by_ann[ann] += 1
                        by_cancer_ann[(cancer, ann)] += 1
        if file_i == 1 or file_i % 100 == 0 or file_i == len(files):
            log(f"Shard {args.shard_index}: {file_i}/{len(files)} files, {total} events")

    out_dir = args.out_dir / "mutation_shards"
    out_dir.mkdir(parents=True, exist_ok=True)
    prefix = out_dir / f"shard_{args.shard_index:02d}"
    with (prefix.with_suffix(".summary.json")).open("w") as out:
        json.dump(
            {
                "shard_index": args.shard_index,
                "shard_count": args.shard_count,
                "files": len(files),
                "total_events": total,
                "bad_rows": bad,
                "annotation_counts": dict(by_ann),
                "cancer_total_counts": dict(by_cancer_total),
                "cancer_annotation_counts": {f"{c}\t{a}": n for (c, a), n in by_cancer_ann.items()},
            },
            out,
        )
    with (prefix.with_suffix(".bins.tsv")).open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["chrom", "bin", "mutation_events"])
        for (chrom, b), count in sorted(bin_counts.items(), key=lambda x: (chrom_key(x[0][0]), x[0][1])):
            writer.writerow([chrom, b, count])


def collect_mutations(args: argparse.Namespace) -> None:
    sizes = read_sizes(args.hg38_sizes)
    annotations = load_annotation_dir(args.hg38_annotation_manifest, sizes)
    genome_bp = sum(sizes.values())
    ann_bp = {ann: total_bp(intervals) for ann, intervals in annotations.items()}
    total = 0
    bad = 0
    by_ann = Counter()
    by_cancer_total = Counter()
    by_cancer_ann = Counter()
    bin_counts = Counter()
    shard_dir = args.out_dir / "mutation_shards"
    shard_paths = sorted(shard_dir.glob("shard_*.summary.json"))
    if not shard_paths:
        raise FileNotFoundError(f"No mutation shard summaries found in {shard_dir}")
    for path in shard_paths:
        data = json.loads(path.read_text())
        total += int(data["total_events"])
        bad += int(data["bad_rows"])
        by_ann.update({k: int(v) for k, v in data["annotation_counts"].items()})
        by_cancer_total.update({k: int(v) for k, v in data["cancer_total_counts"].items()})
        for key, value in data["cancer_annotation_counts"].items():
            cancer, ann = key.split("\t", 1)
            by_cancer_ann[(cancer, ann)] += int(value)
    for path in sorted(shard_dir.glob("shard_*.bins.tsv")):
        with path.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                bin_counts[(row["chrom"], int(row["bin"]))] += int(row["mutation_events"])
    if total == 0:
        raise ValueError(f"Collected zero mutation events from {len(shard_paths)} shard summaries in {shard_dir}")

    rows = []
    for ann in sorted(annotations):
        obs = by_ann[ann] / total if total else math.nan
        exp = ann_bp[ann] / genome_bp if genome_bp else math.nan
        fold = obs / exp if exp and obs == obs else math.nan
        rows.append(
            {
                "annotation": ann,
                "annotation_bp": ann_bp[ann],
                "genome_bp": genome_bp,
                "mutation_events_total": total,
                "mutation_events_in_annotation": by_ann[ann],
                "observed_fraction": obs,
                "expected_fraction": exp,
                "fold_enrichment": fold,
                "log2_enrichment": math.log2(fold) if fold and fold > 0 else math.nan,
            }
        )
    write_table(args.out_dir / "tcga_mutation_annotation_enrichment.tsv", rows)

    cancer_rows = []
    for cancer in sorted(by_cancer_total):
        ct = by_cancer_total[cancer]
        for ann in sorted(annotations):
            obs = by_cancer_ann[(cancer, ann)] / ct if ct else math.nan
            exp = ann_bp[ann] / genome_bp if genome_bp else math.nan
            fold = obs / exp if exp and obs == obs else math.nan
            cancer_rows.append(
                {
                    "cancer": cancer,
                    "annotation": ann,
                    "mutation_events_total": ct,
                    "mutation_events_in_annotation": by_cancer_ann[(cancer, ann)],
                    "fold_enrichment": fold,
                    "log2_enrichment": math.log2(fold) if fold and fold > 0 else math.nan,
                }
            )
    write_table(args.out_dir / "tcga_mutation_annotation_enrichment_by_cancer.tsv", cancer_rows)

    bin_rows = [{"chrom": c, "bin": b, "mutation_events": n} for (c, b), n in sorted(bin_counts.items(), key=lambda x: (chrom_key(x[0][0]), x[0][1]))]
    write_table(args.out_dir / "tcga_mutation_1mb_bins.tsv", bin_rows)
    (args.out_dir / "tcga_mutation_stream_summary.json").write_text(json.dumps({"total_events": total, "bad_rows": bad}, indent=2))


def write_table(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    fields = list(rows[0].keys())
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prepare(args: argparse.Namespace) -> None:
    args.out_dir.mkdir(parents=True, exist_ok=True)
    ann_dir = args.out_dir / "annotations"
    ann_dir.mkdir(parents=True, exist_ok=True)
    hs1_sizes = read_sizes(args.hs1_sizes)
    hg38_sizes = read_sizes(args.hg38_sizes)

    uses_native_hg38_ir = bool(args.hg38_ir_bed or args.hg38_ir_archive)
    needs_hs1_ir = (not args.skip_repeat_analysis) or (not uses_native_hg38_ir)
    hs1_ir = None
    if needs_hs1_ir:
        hs1_ir = read_bed(args.hs1_ir_bed, hs1_sizes)
        write_bed(ann_dir / "hs1_ir_arms.merged.bed", hs1_ir, "hs1_ir_arm")
    if args.hg38_ir_bed:
        hg38_ir = read_bed(args.hg38_ir_bed, hg38_sizes)
        hg38_ir_bed = ann_dir / "hg38_ir_arms.native_merged.bed"
        hg38_ir_source = str(args.hg38_ir_bed)
        hg38_ir_source_type = "native_hg38_bed"
        write_bed(hg38_ir_bed, hg38_ir, "hg38_native_ir_arm")
    elif args.hg38_ir_archive:
        hg38_ir = read_hg38_ir_archive(args.hg38_ir_archive, hg38_sizes)
        hg38_ir_bed = ann_dir / "hg38_ir_arms.native_merged.bed"
        hg38_ir_source = str(args.hg38_ir_archive)
        hg38_ir_source_type = "native_hg38_dw_irf_archive"
        write_bed(hg38_ir_bed, hg38_ir, "hg38_native_ir_arm")
    else:
        if hs1_ir is None:
            raise ValueError("legacy liftover preparation requires --hs1-ir-bed")
        tile_bed(ann_dir / "hs1_ir_arms.merged.bed", ann_dir / "hs1_ir_arms.10kb_tiles.bed", args.liftover_tile_bp)
        lifted = ann_dir / "hg38_ir_arms.lifted_tiles.bed"
        unmapped = ann_dir / "hg38_ir_arms.lifted_tiles.unmapped.bed"
        run([str(args.liftover), str(ann_dir / "hs1_ir_arms.10kb_tiles.bed"), str(args.hs1_to_hg38_chain), str(lifted), str(unmapped)])
        hg38_ir = read_bed(lifted, hg38_sizes)
        hg38_ir_bed = ann_dir / "hg38_ir_arms.lifted_merged.bed"
        hg38_ir_source = str(args.hs1_ir_bed)
        hg38_ir_source_type = "legacy_hs1_to_hg38_liftover"
        write_bed(hg38_ir_bed, hg38_ir, "hg38_lifted_ir_arm")

    mutation_ann_paths = {"IR_arm": hg38_ir_bed}
    write_manifest(mutation_ann_paths, args.out_dir / "hg38_mutation_annotation_manifest.tsv")

    hs1_repeat_manifest = None
    if not args.skip_repeat_analysis:
        hs1_rmsk_bb = ann_dir / "hs1.rmsk.bigBed"
        hs1_rmsk_bed = ann_dir / "hs1.rmsk.raw.bed"
        download(args.hs1_rmsk_url, hs1_rmsk_bb)
        if not hs1_rmsk_bed.exists() or hs1_rmsk_bed.stat().st_size == 0:
            run([str(args.bigbedtobed), str(hs1_rmsk_bb), str(hs1_rmsk_bed)])

        hs1_repeat_paths = parse_repeatmasker(hs1_rmsk_bed, hs1_sizes, ann_dir, "hs1", args.top_families)
        hs1_repeat_manifest = args.out_dir / "hs1_repeat_annotation_manifest.tsv"
        write_manifest(hs1_repeat_paths, hs1_repeat_manifest)

        if hs1_ir is None:
            raise ValueError("repeat analysis requires --hs1-ir-bed")
        ir_repeat_rows = enrichment_for_target(hs1_ir, load_annotation_dir(hs1_repeat_manifest, hs1_sizes), hs1_sizes, "hs1_ir_arm_vs_hs1_repeat")
        # Manuscript enrichment summaries include any-repeat, class, and selected
        # high-coverage family annotations, so every reported repeat annotation is
        # assigned a circular-shift null interval.
        perm_annotations = load_annotation_dir(hs1_repeat_manifest, hs1_sizes)
        perm_rows = [r for r in ir_repeat_rows if r["annotation"] in perm_annotations]
        _rows, perm_summary = add_ir_repeat_permutations(perm_rows, hs1_ir, perm_annotations, hs1_sizes, args.n_permutations, args.seed)
        write_table(args.out_dir / "hs1_ir_repeat_enrichment.tsv", ir_repeat_rows)
        write_table(args.out_dir / "hs1_ir_repeat_enrichment_permutation_summary.tsv", perm_summary)
    (args.out_dir / "prepare_summary.json").write_text(
        json.dumps(
            {
                "hs1_ir_bp": total_bp(hs1_ir) if hs1_ir is not None else None,
                "hg38_ir_bp": total_bp(hg38_ir),
                "hg38_ir_source_type": hg38_ir_source_type,
                "hg38_ir_source": hg38_ir_source,
                "hg38_ir_bed": str(hg38_ir_bed),
                "hs1_repeat_manifest": str(hs1_repeat_manifest) if hs1_repeat_manifest else None,
                "repeat_analysis_skipped": bool(args.skip_repeat_analysis),
                "hg38_mutation_manifest": str(args.out_dir / "hg38_mutation_annotation_manifest.tsv"),
            },
            indent=2,
        )
    )


def repeat_null(args: argparse.Namespace) -> None:
    hs1_sizes = read_sizes(args.hs1_sizes)
    manifest = args.hs1_repeat_manifest or args.out_dir / "hs1_repeat_annotation_manifest.tsv"
    if not manifest.exists():
        raise FileNotFoundError(f"Repeat annotation manifest not found: {manifest}")
    hs1_ir = read_bed(args.hs1_ir_bed, hs1_sizes)
    repeat_annotations = load_annotation_dir(manifest, hs1_sizes)
    ir_repeat_rows = enrichment_for_target(hs1_ir, repeat_annotations, hs1_sizes, "hs1_ir_arm_vs_hs1_repeat")
    perm_annotations = repeat_annotations
    perm_rows = [r for r in ir_repeat_rows if r["annotation"] in perm_annotations]
    _rows, perm_summary = add_ir_repeat_permutations(perm_rows, hs1_ir, perm_annotations, hs1_sizes, args.n_permutations, args.seed)
    write_table(args.out_dir / "hs1_ir_repeat_enrichment.tsv", ir_repeat_rows)
    write_table(args.out_dir / "hs1_ir_repeat_enrichment_permutation_summary.tsv", perm_summary)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["prepare", "repeat-null", "mutation-shard", "collect"])
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--tcga-dir", type=Path, default=Path(str(Path(os.environ.get('DWIRF_TCGA_SNV_DIR', 'data/tcga_snv')))))
    p.add_argument("--hs1-sizes", type=Path, required=True)
    p.add_argument("--hg38-sizes", type=Path)
    p.add_argument("--hs1-ir-bed", type=Path, required=True)
    p.add_argument("--hg38-ir-bed", type=Path)
    p.add_argument("--hg38-ir-archive", type=Path)
    p.add_argument("--liftover", type=Path)
    p.add_argument("--bigbedtobed", type=Path)
    p.add_argument("--hs1-to-hg38-chain", type=Path)
    p.add_argument("--hs1-rmsk-url", default="https://t2t.gi.ucsc.edu/chm13/hub/t2t-chm13-v2.0/rmsk/rmsk.bigBed")
    p.add_argument("--top-families", type=int, default=40)
    p.add_argument("--n-permutations", type=int, default=1000)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--liftover-tile-bp", type=int, default=10000)
    p.add_argument("--skip-repeat-analysis", action="store_true")
    p.add_argument("--hg38-annotation-manifest", type=Path)
    p.add_argument("--hs1-repeat-manifest", type=Path)
    p.add_argument("--shard-index", type=int, default=0)
    p.add_argument("--shard-count", type=int, default=1)
    p.add_argument("--max-files", type=int)
    p.add_argument("--bin-size", type=int, default=1_000_000)
    args = p.parse_args()
    if args.mode == "prepare":
        if args.hg38_ir_bed and args.hg38_ir_archive:
            p.error("prepare accepts at most one of --hg38-ir-bed and --hg38-ir-archive")
        missing = [
            name
            for name in ("hg38_sizes", "liftover", "bigbedtobed", "hs1_to_hg38_chain")
            if getattr(args, name) is None
        ]
        if args.hg38_ir_bed or args.hg38_ir_archive:
            missing = [name for name in missing if name not in {"liftover", "hs1_to_hg38_chain"}]
        if args.skip_repeat_analysis:
            missing = [name for name in missing if name != "bigbedtobed"]
        if missing:
            p.error("prepare requires " + ", ".join("--" + name.replace("_", "-") for name in missing))
    if args.mode in {"mutation-shard", "collect"} and args.hg38_sizes is None:
        p.error(f"{args.mode} requires --hg38-sizes")
    if args.mode in {"mutation-shard", "collect"} and not args.hg38_annotation_manifest:
        args.hg38_annotation_manifest = args.out_dir / "hg38_mutation_annotation_manifest.tsv"
    return args


def main() -> int:
    args = parse_args()
    if args.mode == "prepare":
        prepare(args)
    elif args.mode == "repeat-null":
        repeat_null(args)
    elif args.mode == "mutation-shard":
        process_mutation_shard(args)
    elif args.mode == "collect":
        collect_mutations(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
