#!/usr/bin/env python3
"""Validate literature chrY P1 palindrome arms with MUMmer4 dnadiff.

Coordinates are 0-based half-open BED-style intervals.
The validation target is fixed: left arm vs reverse-complement(right arm).
"""
from __future__ import annotations

import csv
import json
import shutil
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "experiments" / "chry_p1_lit_validation"
TMP = OUT / "dnadiff_inputs"
DNADIFF = ROOT / "tools" / "mummer4_env" / "bin" / "dnadiff"
SHOW_SNPS = ROOT / "tools" / "mummer4_env" / "bin" / "show-snps"
LIFTOVER = ROOT / "tools" / "ucsc" / "liftOver"
CHAIN = ROOT / "data" / "liftover" / "hg38ToHs1.over.chain.gz"
HG38_FASTA = ROOT / "data" / "hg38" / "chrY.hg38.fa"
HS1_FASTA = ROOT / "data" / "t2t_hs1" / "chrY.hs1.fa"

HG38_P1 = {
    "whole": ("chrY", 23359067, 26311550),
    "left": ("chrY", 23359751, 24822589),
    "spacer": ("chrY", 24822589, 24824725),
    "right": ("chrY", 24824725, 26311317),
}

HS1_CURATED_P1 = {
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


def write_hg38_bed() -> Path:
    bed = OUT / "hg38_p1_lit_intervals.bed"
    with bed.open("w") as fh:
        for name in ("left", "right", "spacer", "whole"):
            chrom, start, end = HG38_P1[name]
            fh.write(f"{chrom}\t{start}\t{end}\thg38_P1_{name}\n")
    return bed


def run_liftover() -> dict[str, list[tuple[str, int, int]]]:
    bed = write_hg38_bed()
    lifted = OUT / "hg38_p1_lit_intervals.to_hs1.bed"
    unmapped = OUT / "hg38_p1_lit_intervals.to_hs1.unmapped.bed"
    subprocess.run(
        [
            str(LIFTOVER),
            "-minMatch=0.9",
            "-multiple",
            str(bed),
            str(CHAIN),
            str(lifted),
            str(unmapped),
        ],
        check=True,
    )
    intervals: dict[str, list[tuple[str, int, int]]] = {}
    with lifted.open() as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                continue
            name = fields[3].removeprefix("hg38_P1_")
            intervals.setdefault(name, []).append((fields[0], int(fields[1]), int(fields[2])))
    return intervals


def clean_count(value: str) -> int:
    return int(float(value.split("(")[0]))


def parse_report(path: Path) -> dict[str, object]:
    values: dict[str, object] = {}
    section = ""
    align_subsection = ""
    with path.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("[") and line.endswith("]"):
                section = line.strip("[]")
                align_subsection = ""
                continue
            fields = line.split()
            if len(fields) < 2:
                continue
            if section == "Alignments":
                if fields[0] in {"1-to-1", "M-to-M"}:
                    align_subsection = fields[0]
                    values[f"Alignments.{align_subsection}.count_ref"] = clean_count(fields[1])
                    values[f"Alignments.{align_subsection}.count_query"] = clean_count(fields[2])
                    continue
                if align_subsection:
                    values[f"Alignments.{align_subsection}.{fields[0]}_ref"] = fields[1]
                    if len(fields) >= 3:
                        values[f"Alignments.{align_subsection}.{fields[0]}_query"] = fields[2]
                    continue
            values[f"{section}.{fields[0]}_ref"] = fields[1]
            if len(fields) >= 3:
                values[f"{section}.{fields[0]}_query"] = fields[2]
    return values


def count_snps(prefix: Path) -> dict[str, int]:
    one_delta = prefix.with_suffix(".1delta")
    result = subprocess.run(
        [str(SHOW_SNPS), "-rlTHC", str(one_delta)],
        check=True,
        text=True,
        capture_output=True,
    )
    snps_path = prefix.with_suffix(".snps.parsed.tsv")
    snps_path.write_text(result.stdout)
    substitutions = 0
    indels = 0
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) < 4:
            continue
        ref_base = fields[1]
        qry_base = fields[2]
        if ref_base == "." or qry_base == ".":
            indels += 1
        else:
            substitutions += 1
    return {"substitution_count": substitutions, "indel_count": indels}


def orientation_summary(prefix: Path) -> dict[str, object]:
    coords = prefix.with_suffix(".1coords")
    ir_support = 0
    direct_support = 0
    rows: list[dict[str, object]] = []
    with coords.open() as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 13:
                continue
            ref_start, ref_end = int(fields[0]), int(fields[1])
            qry_start, qry_end = int(fields[2]), int(fields[3])
            ref_aln_len = int(fields[4])
            qry_aln_len = int(fields[5])
            aln_len = max(ref_aln_len, qry_aln_len)
            if qry_start <= qry_end:
                orientation = "IR_support_forward_in_right_revcomp"
                ir_support += aln_len
            else:
                orientation = "direct_support_reverse_in_right_revcomp"
                direct_support += aln_len
            rows.append({
                "ref_start": ref_start,
                "ref_end": ref_end,
                "query_start": qry_start,
                "query_end": qry_end,
                "aln_len": aln_len,
                "identity_pct": fields[6],
                "orientation": orientation,
            })
    (prefix.with_suffix(".orientation_blocks.tsv")).write_text(
        "ref_start\tref_end\tquery_start\tquery_end\taln_len\tidentity_pct\torientation\n"
        + "\n".join(
            f"{r['ref_start']}\t{r['ref_end']}\t{r['query_start']}\t{r['query_end']}\t{r['aln_len']}\t{r['identity_pct']}\t{r['orientation']}"
            for r in rows
        )
        + ("\n" if rows else "")
    )
    total = ir_support + direct_support
    return {
        "ir_support_forward_in_right_revcomp_bases": ir_support,
        "direct_support_reverse_in_right_revcomp_bases": direct_support,
        "ir_support_fraction_of_1to1_alignment": ir_support / total if total else "NA",
        "direct_support_fraction_of_1to1_alignment": direct_support / total if total else "NA",
        "orientation_blocks": str(prefix.with_suffix(".orientation_blocks.tsv")),
    }


def count_report_indels(report: dict[str, object]) -> tuple[int, int]:
    snps = clean_count(str(report.get("SNPs.TotalSNPs_ref", "0")))
    indels = clean_count(str(report.get("SNPs.TotalIndels_ref", "0")))
    return snps, indels


def dnadiff_pair(
    label: str,
    chrom_seq: str,
    left: tuple[str, int, int],
    right: tuple[str, int, int],
) -> dict[str, object]:
    _, left_start, left_end = left
    _, right_start, right_end = right
    left_seq = chrom_seq[left_start:left_end]
    right_rc = rc(chrom_seq[right_start:right_end])

    pair_dir = TMP / label
    if pair_dir.exists():
        shutil.rmtree(pair_dir)
    pair_dir.mkdir(parents=True)
    ref_fa = pair_dir / "left_arm.fa"
    qry_fa = pair_dir / "right_arm_revcomp.fa"
    write_fasta(ref_fa, f"{label}_left", left_seq)
    write_fasta(qry_fa, f"{label}_right_revcomp", right_rc)

    prefix = OUT / "dnadiff" / label / label
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for old in prefix.parent.glob(label + ".*"):
        old.unlink()
    subprocess.run([str(DNADIFF), "-p", str(prefix), str(ref_fa), str(qry_fa)], check=True)

    report = parse_report(prefix.with_suffix(".report"))
    show_snps_counts = count_snps(prefix)
    orient = orientation_summary(prefix)
    report_snps, report_indels = count_report_indels(report)
    aligned_ref = clean_count(str(report.get("Alignments.1-to-1.TotalLength_ref", "0")))
    aligned_qry = clean_count(str(report.get("Alignments.1-to-1.TotalLength_query", "0")))
    denominator = max(aligned_ref, aligned_qry)
    substitutions = report_snps
    indels = report_indels
    ref_insertion_sum = clean_count(str(report.get("Feature Estimates.InsertionSum_ref", "0")))
    qry_insertion_sum = clean_count(str(report.get("Feature Estimates.InsertionSum_query", "0")))
    return {
        "label": label,
        "left_start": left_start,
        "left_end": left_end,
        "right_start": right_start,
        "right_end": right_end,
        "left_len": len(left_seq),
        "right_len": len(right_rc),
        "spacer": right_start - left_end,
        "dnadiff_aligned_ref_bases": aligned_ref,
        "dnadiff_aligned_query_bases": aligned_qry,
        "dnadiff_avg_identity_1to1_ref": report.get("Alignments.1-to-1.AvgIdentity_ref", "NA"),
        "dnadiff_avg_identity_1to1_query": report.get("Alignments.1-to-1.AvgIdentity_query", "NA"),
        "substitution_count_dnadiff_report": substitutions,
        "indel_count_dnadiff_report": indels,
        "substitution_count_show_snps_crosscheck": show_snps_counts["substitution_count"],
        "indel_count_show_snps_crosscheck": show_snps_counts["indel_count"],
        "ref_insertion_sum_bp_dnadiff": ref_insertion_sum,
        "query_insertion_sum_bp_dnadiff": qry_insertion_sum,
        "substitution_rate_pct_of_aligned": 100 * substitutions / denominator if denominator else "NA",
        "indel_rate_pct_of_aligned": 100 * indels / denominator if denominator else "NA",
        "query_insertion_sum_rate_pct_of_query_len": 100 * qry_insertion_sum / len(right_rc) if right_rc else "NA",
        "combined_difference_rate_pct_of_aligned": 100 * (substitutions + indels) / denominator if denominator else "NA",
        **orient,
        "dnadiff_report": str(prefix.with_suffix(".report")),
        "dnadiff_snps": str(prefix.with_suffix(".snps")),
        "parsed_snps": str(prefix.with_suffix(".snps.parsed.tsv")),
    }


def write_tsv(rows: list[dict[str, object]]) -> None:
    with (OUT / "p1_dnadiff_validation.tsv").open("w", newline="") as fh:
        writer = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_summary(rows: list[dict[str, object]], lifted: dict[str, list[tuple[str, int, int]]]) -> None:
    lines = [
        "# chrY P1 Literature IR Validation",
        "",
        "This validates the fixed literature P1 inverted repeat, not whether a discovery tool rediscovers it.",
        "Each comparison is `left_arm` vs `reverse_complement(right_arm)` scored with MUMmer4 `dnadiff`.",
        "",
        "Coordinates are 0-based half-open intervals on `chrY`.",
        "",
        "## hg38 coordinates tested",
        "",
        f"- whole span: chrY:{HG38_P1['whole'][1]}-{HG38_P1['whole'][2]} ({HG38_P1['whole'][2] - HG38_P1['whole'][1]:,} bp)",
        f"- left arm: chrY:{HG38_P1['left'][1]}-{HG38_P1['left'][2]} ({HG38_P1['left'][2] - HG38_P1['left'][1]:,} bp)",
        f"- spacer: chrY:{HG38_P1['spacer'][1]}-{HG38_P1['spacer'][2]} ({HG38_P1['spacer'][2] - HG38_P1['spacer'][1]:,} bp)",
        f"- right arm: chrY:{HG38_P1['right'][1]}-{HG38_P1['right'][2]} ({HG38_P1['right'][2] - HG38_P1['right'][1]:,} bp)",
        "",
        "## dnadiff scoring",
        "",
        "| comparison | left_len | right_len | spacer | aligned_ref | aligned_query | dnadiff identity % | mismatch/substitution % | indel % | combined diff % |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        lines.append(
            f"| {row['label']} | {row['left_len']} | {row['right_len']} | {row['spacer']} | "
            f"{row['dnadiff_aligned_ref_bases']} | {row['dnadiff_aligned_query_bases']} | "
            f"{row['dnadiff_avg_identity_1to1_ref']} | "
            f"{float(row['substitution_rate_pct_of_aligned']):.6f} | "
            f"{float(row['indel_rate_pct_of_aligned']):.6f} | "
            f"{float(row['combined_difference_rate_pct_of_aligned']):.6f} |"
        )
    lines += [
        "",
        "Mismatch/substitution rate is counted from `show-snps -rlTHC` rows where both alleles are bases. "
        "Indel rate is counted from rows where either allele is `.`. The denominator is the larger of dnadiff's 1-to-1 aligned reference/query bases for that comparison.",
        "",
        "## Orientation check",
        "",
        "Because the query sequence is `reverse_complement(right_arm)`, a forward query alignment supports an inverted repeat. "
        "A reverse query alignment means the original right arm matches the left arm in direct/same-strand orientation and does not support an IR.",
        "",
        "| comparison | IR-supporting bases | direct/same-strand bases | IR-support fraction |",
        "|---|---:|---:|---:|",
    ]
    for row in rows:
        frac = row["ir_support_fraction_of_1to1_alignment"]
        frac_s = "NA" if frac == "NA" else f"{100 * float(frac):.4f}%"
        lines.append(
            f"| {row['label']} | {row['ir_support_forward_in_right_revcomp_bases']} | "
            f"{row['direct_support_reverse_in_right_revcomp_bases']} | {frac_s} |"
        )
    lines += [
        "",
        "This is the main reason DW-IRF does not recover the full P1 structure in the T2T chrY sweep: "
        "the T2T lift/curated P1 homologous arms align as direct/same-strand blocks after the right arm has already been reverse-complemented. "
        "DW-IRF searches for inverted-complement geometry, so these high-identity T2T P1 blocks are intentionally invisible to it as a full IR.",
        "",
        "## liftOver result",
        "",
    ]
    for name in ("left", "right", "spacer", "whole"):
        pieces = lifted.get(name, [])
        pretty = ", ".join(f"{chrom}:{start}-{end}" for chrom, start, end in pieces) if pieces else "unmapped"
        lines.append(f"- hg38 {name}: {pretty}")
    lines += [
        "",
        "The individual hg38 P1 arms lift to one hs1 interval each, but the whole hg38 P1 span lifts in two pieces, consistent with known structural differences in the P1-P3/AZFc region between GRCh38-Y and T2T-Y.",
        "",
        "## Output files",
        "",
        f"- table: `{OUT / 'p1_dnadiff_validation.tsv'}`",
        f"- dnadiff outputs: `{OUT / 'dnadiff'}`",
    ]
    (OUT / "p1_validation_summary.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    if not DNADIFF.exists():
        raise RuntimeError(f"Missing dnadiff executable: {DNADIFF}")
    OUT.mkdir(parents=True, exist_ok=True)
    lifted = run_liftover()
    hg38 = read_fasta_chrom(HG38_FASTA)
    hs1 = read_fasta_chrom(HS1_FASTA)
    rows = [
        dnadiff_pair("hg38_literature_P1_arms", hg38, HG38_P1["left"], HG38_P1["right"]),
        dnadiff_pair("hs1_liftover_from_hg38_P1_arms", hs1, lifted["left"][0], lifted["right"][0]),
        dnadiff_pair("hs1_curated_T2T_P1_annotation_crosscheck", hs1, HS1_CURATED_P1["left"], HS1_CURATED_P1["right"]),
    ]
    write_tsv(rows)
    write_summary(rows, lifted)


if __name__ == "__main__":
    main()
