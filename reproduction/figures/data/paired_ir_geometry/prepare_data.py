#!/usr/bin/env python3
"""Build a compact geometry table for mutation-linked same-IR pairs."""

import argparse
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent / "data"
HPRC_MAPPING = ROOT / "reproduction/figures/data/hprc_inversions/data/inversion_ir_mapping.tsv"
TCGA_MAPPING = (
    ROOT
    / "experiments/tcga_sv_ir_enrichment_hg38_20260910"
    / "tacc_compact_outputs/results/sv_ir_mapping.tsv"
)


def validate_arm_membership(
    frame: pd.DataFrame,
    left_start: str,
    left_end: str,
    right_start: str,
    right_end: str,
) -> None:
    """Confirm each retained mapping places one breakpoint in each IR arm."""
    valid = (
        frame.left_breakpoint.between(frame[left_start], frame[left_end], inclusive="both")
        & frame.right_breakpoint.between(frame[right_start], frame[right_end], inclusive="both")
    )
    if not valid.all():
        raise ValueError(f"{int((~valid).sum())} mappings fail paired-arm membership")


def collapse_ir_geometry(
    frame: pd.DataFrame,
    *,
    cohort: str,
    genome_build: str,
    event_class: str,
    chrom: str,
    ir_index: str,
    ir_catalog_id: str,
    left_start: str,
    left_end: str,
    right_start: str,
    right_end: str,
    event_key: str,
    sample_key: str,
    orientation: str,
) -> pd.DataFrame:
    key = [chrom, ir_index]
    coordinate_columns = [ir_catalog_id, left_start, left_end, right_start, right_end]
    inconsistent = frame.groupby(key, observed=True)[coordinate_columns].nunique().gt(1).any(axis=1)
    if inconsistent.any():
        raise ValueError(f"{int(inconsistent.sum())} catalogue IR keys have inconsistent coordinates")

    geometry = (
        frame.groupby(key, observed=True, sort=True)
        .agg(
            ir_catalog_id=(ir_catalog_id, "first"),
            left_start_0based=(left_start, "first"),
            left_end_0based=(left_end, "first"),
            right_start_0based=(right_start, "first"),
            right_end_0based=(right_end, "first"),
            supporting_event_count=(event_key, "nunique"),
            supporting_sample_count=(sample_key, "nunique"),
            supporting_mapping_count=(event_key, "size"),
            orientation_support=(orientation, lambda values: ",".join(sorted(set(values)))),
        )
        .reset_index()
        .rename(columns={chrom: "chrom", ir_index: "ir_index"})
    )
    geometry.insert(0, "cohort", cohort)
    geometry.insert(1, "genome_build", genome_build)
    geometry.insert(2, "event_class", event_class)
    geometry["left_arm_length_bp"] = geometry.left_end_0based - geometry.left_start_0based
    geometry["right_arm_length_bp"] = geometry.right_end_0based - geometry.right_start_0based
    geometry["mean_arm_length_bp"] = (
        geometry.left_arm_length_bp + geometry.right_arm_length_bp
    ) / 2
    geometry["spacer_length_bp"] = geometry.right_start_0based - geometry.left_end_0based
    if (geometry[["left_arm_length_bp", "right_arm_length_bp", "spacer_length_bp"]] <= 0).any().any():
        raise ValueError("Non-positive arm or spacer length in associated IR geometry")
    return geometry


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hprc-mapping", type=Path, default=HPRC_MAPPING)
    parser.add_argument("--tcga-mapping", type=Path, default=TCGA_MAPPING)
    parser.add_argument("--out-dir", type=Path, default=OUT)
    args = parser.parse_args()
    for source in (args.hprc_mapping, args.tcga_mapping):
        if not source.is_file():
            parser.error(f"External mapping file not found: {source}")
    hprc = pd.read_csv(args.hprc_mapping, sep="\t")
    validate_arm_membership(
        hprc,
        "left_start_0based",
        "left_end_0based",
        "right_start_0based",
        "right_end_0based",
    )
    hprc["orientation_class"] = "PAV_INV"
    hprc_geometry = collapse_ir_geometry(
        hprc,
        cohort="HPRC PAV inversions",
        genome_build="CHM13v2",
        event_class="authoritative PAV INV",
        chrom="chrom",
        ir_index="ir_index_within_chrom",
        ir_catalog_id="ir_raw_call_id",
        left_start="left_start_0based",
        left_end="left_end_0based",
        right_start="right_start_0based",
        right_end="right_end_0based",
        event_key="event_id",
        sample_key="sample_id",
        orientation="orientation_class",
    )

    tcga = pd.read_csv(args.tcga_mapping, sep="\t")
    tcga = tcga[tcga.strand1.eq(tcga.strand2) & tcga.strand1.isin(["+", "-"])].copy()
    tcga["event_key"] = tcga.file_id.astype(str) + ":" + tcga.event_index.astype(str)
    tcga["orientation_class"] = tcga.strand1 + tcga.strand2
    validate_arm_membership(tcga, "left_start", "left_end", "right_start", "right_end")
    tcga_geometry = collapse_ir_geometry(
        tcga,
        cohort="TCGA inversion-compatible BNDs",
        genome_build="hg38",
        event_class="same-strand BND (++/--)",
        chrom="ir_chrom",
        ir_index="ir_index",
        ir_catalog_id="ir_catalog_id",
        left_start="left_start",
        left_end="left_end",
        right_start="right_start",
        right_end="right_end",
        event_key="event_key",
        sample_key="tumor_sample",
        orientation="orientation_class",
    )

    geometry = pd.concat([hprc_geometry, tcga_geometry], ignore_index=True)
    geometry = geometry.sort_values(["cohort", "chrom", "ir_index"], kind="stable")

    source_counts = {
        "HPRC PAV inversions": (len(hprc), hprc.event_id.nunique()),
        "TCGA inversion-compatible BNDs": (len(tcga), tcga.event_key.nunique()),
    }
    summary_rows = []
    for cohort, part in geometry.groupby("cohort", sort=False):
        mapping_count, event_count = source_counts[cohort]
        summary_rows.append(
            {
                "cohort": cohort,
                "genome_build": part.genome_build.iloc[0],
                "event_class": part.event_class.iloc[0],
                "source_mapping_count": mapping_count,
                "source_unique_event_count": event_count,
                "associated_unique_ir_count": len(part),
                "median_mean_arm_length_bp": part.mean_arm_length_bp.median(),
                "q25_mean_arm_length_bp": part.mean_arm_length_bp.quantile(0.25),
                "q75_mean_arm_length_bp": part.mean_arm_length_bp.quantile(0.75),
                "median_spacer_length_bp": part.spacer_length_bp.median(),
                "q25_spacer_length_bp": part.spacer_length_bp.quantile(0.25),
                "q75_spacer_length_bp": part.spacer_length_bp.quantile(0.75),
            }
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    geometry.to_csv(args.out_dir / "paired_ir_geometry.tsv", sep="\t", index=False)
    pd.DataFrame(summary_rows).to_csv(args.out_dir / "geometry_summary.tsv", sep="\t", index=False)
    print(f"Wrote {len(geometry):,} unique associated IRs")


if __name__ == "__main__":
    main()
