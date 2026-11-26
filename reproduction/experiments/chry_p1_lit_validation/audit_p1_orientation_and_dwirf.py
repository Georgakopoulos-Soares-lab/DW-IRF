#!/usr/bin/env python3
"""Audit hg38/T2T P1 orientation and DW-IRF recovery.

This intentionally separates orientation tests from dnadiff's default
best-orientation behavior. Coordinates are 0-based half-open in the report,
while MUMmer block coordinates are 1-based within extracted arms.
"""
from __future__ import annotations

import csv
import json
import shutil
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "experiments" / "chry_p1_lit_validation"
AUDIT = OUT / "orientation_audit"
NUCMER = ROOT / "tools" / "mummer4_env" / "bin" / "nucmer"
DELTA_FILTER = ROOT / "tools" / "mummer4_env" / "bin" / "delta-filter"
SHOW_COORDS = ROOT / "tools" / "mummer4_env" / "bin" / "show-coords"
HG38_FASTA = ROOT / "data" / "hg38" / "chrY.hg38.fa"
HS1_FASTA = ROOT / "data" / "t2t_hs1" / "chrY.hs1.fa"

HG38_P1 = {
    "left": ("chrY", 23359751, 24822589),
    "right": ("chrY", 24824725, 26311317),
}

HS1_LIFTOVER_FROM_HG38_P1 = {
    "left": ("chrY", 24065905, 25503341),
    "right": ("chrY", 25652702, 27123221),
}

HS1_LIFTOVER_FROM_HG38_P1_STRANDS = {
    "left": "-",
    "right": "+",
}

HS1_CURATED_T2T_P1 = {
    "left": ("chrY", 24167431, 25503792),
    "right": ("chrY", 25787351, 27122770),
}

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(seq: str) -> str:
    return seq.translate(COMP)[::-1].upper()


def read_fasta_chrom(path: Path, chrom: str = "chrY") -> str:
    seq: list[str] = []
    active = False
    with path.open() as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                active = name == chrom or (chrom == "chrY" and name in {"Y", "CP086569.2"})
            elif active:
                seq.append(line.upper())
    if not seq:
        raise RuntimeError(f"{chrom} not found in {path}")
    return "".join(seq)


def write_fasta(path: Path, name: str, seq: str) -> None:
    with path.open("w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 80):
            fh.write(seq[i : i + 80] + "\n")


def extract(seq: str, interval: tuple[str, int, int]) -> str:
    _, start, end = interval
    return seq[start:end].upper()


def orient_seq_to_hg38_source(seq: str, strand: str) -> str:
    return rc(seq) if strand == "-" else seq.upper()


def parse_coords(path: Path, right_len: int, right_is_rc_query: bool) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    if not path.exists():
        return rows
    with path.open() as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 13:
                continue
            ref_start, ref_end = int(fields[0]), int(fields[1])
            qry_start, qry_end = int(fields[2]), int(fields[3])
            aln_len = max(int(fields[4]), int(fields[5]))
            query_forward = qry_start <= qry_end
            if right_is_rc_query:
                biological_orientation = "inverted" if query_forward else "direct"
                q_lo = min(qry_start, qry_end)
                q_hi = max(qry_start, qry_end)
                right_start_0 = right_len - q_hi
                right_end_0 = right_len - q_lo + 1
            else:
                biological_orientation = "direct" if query_forward else "inverted"
                q_lo = min(qry_start, qry_end)
                q_hi = max(qry_start, qry_end)
                right_start_0 = q_lo - 1
                right_end_0 = q_hi
            rows.append(
                {
                    "ref_start_1based": ref_start,
                    "ref_end_1based": ref_end,
                    "query_start_1based": qry_start,
                    "query_end_1based": qry_end,
                    "left_start_0based": min(ref_start, ref_end) - 1,
                    "left_end_0based": max(ref_start, ref_end),
                    "right_start_0based": right_start_0,
                    "right_end_0based": right_end_0,
                    "aln_len": aln_len,
                    "identity_pct": float(fields[6]),
                    "query_forward": query_forward,
                    "biological_orientation": biological_orientation,
                }
            )
    return rows


def run_nucmer(label: str, left_seq: str, right_seq: str, right_is_rc_query: bool, mode: str) -> dict[str, object]:
    run_dir = AUDIT / label / mode
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    ref = run_dir / "left.fa"
    qry = run_dir / ("right_rc.fa" if right_is_rc_query else "right.fa")
    prefix = run_dir / label
    write_fasta(ref, f"{label}_left", left_seq)
    write_fasta(qry, f"{label}_{'right_rc' if right_is_rc_query else 'right'}", right_seq)
    cmd = [str(NUCMER), "--maxmatch", "-l", "20", "-c", "65", "-p", str(prefix)]
    if mode == "forward_only":
        cmd.append("--forward")
    elif mode == "reverse_only":
        cmd.append("--reverse")
    cmd.extend([str(ref), str(qry)])
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    one_delta = prefix.with_suffix(".1delta")
    with one_delta.open("w") as fh:
        subprocess.run([str(DELTA_FILTER), "-1", str(prefix.with_suffix(".delta"))], check=True, stdout=fh)
    coords_path = prefix.with_suffix(".1coords")
    result = subprocess.run(
        [str(SHOW_COORDS), "-THrcl", str(one_delta)],
        check=True,
        text=True,
        capture_output=True,
    )
    coords_path.write_text(result.stdout)
    rows = parse_coords(coords_path, len(right_seq), right_is_rc_query)
    total = sum(int(r["aln_len"]) for r in rows)
    inverted = sum(int(r["aln_len"]) for r in rows if r["biological_orientation"] == "inverted")
    direct = sum(int(r["aln_len"]) for r in rows if r["biological_orientation"] == "direct")
    return {
        "label": label,
        "query": "right_rc" if right_is_rc_query else "right_direct",
        "nucmer_mode": mode,
        "block_count": len(rows),
        "aligned_bases_sum": total,
        "inverted_support_bases": inverted,
        "direct_support_bases": direct,
        "inverted_support_fraction": inverted / total if total else "NA",
        "direct_support_fraction": direct / total if total else "NA",
        "max_block_len": max((int(r["aln_len"]) for r in rows), default=0),
        "coords": str(coords_path),
    }, rows


def read_dwirf_rows(path: Path) -> list[dict[str, str]]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def overlap(a0: int, a1: int, b0: int, b1: int) -> int:
    return max(0, min(a1, b1) - max(a0, b0))


def summarize_dwirf_hg38() -> dict[str, object]:
    path = OUT / "dwirf_hg38_D1464974" / "dw_irf_alignout_calls_D1464974.tsv"
    rows = read_dwirf_rows(path)
    left = HG38_P1["left"]
    right = HG38_P1["right"]
    hits = []
    for row in rows:
        ls, le, rs, re = (int(row[k]) for k in ("left_start", "left_end", "right_start", "right_end"))
        left_overlap = overlap(ls, le, left[1], left[2])
        right_overlap = overlap(rs, re, right[1], right[2])
        if left_overlap or right_overlap:
            hits.append(
                {
                    "call_id": row["call_id"],
                    "left_start": ls,
                    "left_end": le,
                    "right_start": rs,
                    "right_end": re,
                    "arm_length": int(row["arm_length"]),
                    "score": int(row["score"]),
                    "left_overlap_bp": left_overlap,
                    "right_overlap_bp": right_overlap,
                }
            )
    hits.sort(key=lambda r: (-int(r["arm_length"]), int(r["left_start"])))
    return {
        "run_tsv": str(path),
        "total_alignout_rows": len(rows),
        "p1_overlapping_rows": len(hits),
        "max_p1_overlap_arm_length": hits[0]["arm_length"] if hits else 0,
        "top_p1_hits": hits[:10],
    }


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str] | None = None) -> None:
    if fieldnames is None:
        fieldnames = list(rows[0]) if rows else []
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    AUDIT.mkdir(parents=True, exist_ok=True)
    hg38 = read_fasta_chrom(HG38_FASTA)
    hs1 = read_fasta_chrom(HS1_FASTA)
    interval_sets = {
        "hg38_literature_P1": (hg38, HG38_P1),
        "hs1_liftover_from_hg38_P1": (hs1, HS1_LIFTOVER_FROM_HG38_P1),
        "hs1_curated_T2T_P1": (hs1, HS1_CURATED_T2T_P1),
    }
    summaries: list[dict[str, object]] = []
    block_rows: list[dict[str, object]] = []
    for label, (chrom_seq, intervals) in interval_sets.items():
        left_seq = extract(chrom_seq, intervals["left"])
        right_seq = extract(chrom_seq, intervals["right"])
        for query_name, query_seq, is_rc in (
            ("right_direct", right_seq, False),
            ("right_rc", rc(right_seq), True),
        ):
            for mode in ("both_orientations", "forward_only", "reverse_only"):
                summary, rows = run_nucmer(f"{label}_{query_name}", left_seq, query_seq, is_rc, mode)
                summaries.append(summary)
                for rank, row in enumerate(rows, start=1):
                    out = dict(summary)
                    out.pop("coords")
                    out.update({"block_rank": rank, **row})
                    block_rows.append(out)
    lifted_left_hg38_oriented = orient_seq_to_hg38_source(
        extract(hs1, HS1_LIFTOVER_FROM_HG38_P1["left"]),
        HS1_LIFTOVER_FROM_HG38_P1_STRANDS["left"],
    )
    lifted_right_hg38_oriented = orient_seq_to_hg38_source(
        extract(hs1, HS1_LIFTOVER_FROM_HG38_P1["right"]),
        HS1_LIFTOVER_FROM_HG38_P1_STRANDS["right"],
    )
    for query_name, query_seq, is_rc in (
        ("right_direct_hg38_oriented", lifted_right_hg38_oriented, False),
        ("right_rc_hg38_oriented", rc(lifted_right_hg38_oriented), True),
    ):
        for mode in ("both_orientations", "forward_only", "reverse_only"):
            summary, rows = run_nucmer(
                f"hs1_liftover_from_hg38_P1_strand_aware_{query_name}",
                lifted_left_hg38_oriented,
                query_seq,
                is_rc,
                mode,
            )
            summaries.append(summary)
            for rank, row in enumerate(rows, start=1):
                out = dict(summary)
                out.pop("coords")
                out.update({"block_rank": rank, **row})
                block_rows.append(out)
    write_tsv(AUDIT / "p1_nucmer_orientation_summary.tsv", summaries)
    write_tsv(AUDIT / "p1_nucmer_orientation_blocks.tsv", block_rows)
    dwirf = summarize_dwirf_hg38()
    (AUDIT / "hg38_dwirf_p1_recovery_summary.json").write_text(json.dumps(dwirf, indent=2) + "\n")
    print(f"Wrote orientation audit to {AUDIT}")


if __name__ == "__main__":
    main()
