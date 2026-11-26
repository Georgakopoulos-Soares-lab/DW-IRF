#!/usr/bin/env python3
"""Combine and validate the seven-primate comparative summary tables."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SPECIES = [
    "human",
    "chimpanzee",
    "bonobo",
    "gorilla",
    "sumatran_orangutan",
    "bornean_orangutan",
    "siamang",
]


def main() -> None:
    chromosome_parts = []
    genome_parts = []
    validations = []
    for species in SPECIES:
        chromosome_parts.append(
            pd.read_csv(DATA / f"{species}.chromosome_arm_coverage.tsv", sep="\t")
        )
        genome_parts.append(pd.read_csv(DATA / f"{species}.genome_summary.tsv", sep="\t"))
        validations.append(json.loads((DATA / f"{species}.validation.json").read_text()))

    chromosome = pd.concat(chromosome_parts, ignore_index=True)
    genome = pd.concat(genome_parts, ignore_index=True)
    longest = pd.read_csv(DATA / "largest_ir_by_genome.tsv", sep="\t")
    if set(longest.species) != set(SPECIES) or longest.species.duplicated().any():
        raise ValueError("Longest-IR table does not contain exactly one row per species")
    if not (longest.mean_arm_len >= longest.min_arm_len).all():
        raise ValueError("Longest-IR table contains inconsistent arm-length fields")
    genome = genome.merge(
        longest[["species", "assembly", "mean_arm_len"]].rename(
            columns={"mean_arm_len": "max_arm_bp"}
        ),
        on=["species", "assembly"],
        how="left",
        validate="one_to_one",
    )
    chromosome["species"] = pd.Categorical(
        chromosome.species, categories=SPECIES, ordered=True
    )
    genome["species"] = pd.Categorical(genome.species, categories=SPECIES, ordered=True)
    chromosome = chromosome.sort_values(["species"], kind="stable").reset_index(drop=True)
    genome = genome.sort_values("species").reset_index(drop=True)

    if genome.species.astype(str).tolist() != SPECIES:
        raise ValueError("Genome table does not contain exactly one row per expected species")
    for row in genome.itertuples(index=False):
        part = chromosome[chromosome.species == row.species]
        checks = {
            "genome_bp": int(part.chromosome_length_bp.sum()),
            "N_IRs": int(part.N_IRs.sum()),
            "arm_union_bp": int(part.arm_union_bp.sum()),
        }
        for field, observed in checks.items():
            if observed != int(getattr(row, field)):
                raise ValueError(
                    f"{row.species}: chromosome sum for {field} is {observed}, "
                    f"but genome table reports {getattr(row, field)}"
                )
        expected_fraction = row.arm_union_bp / row.genome_bp
        if not np.isclose(expected_fraction, row.arm_coverage_fraction, atol=1e-12):
            raise ValueError(f"{row.species}: inconsistent genome coverage fraction")
        chromosome_fraction = part.arm_union_bp / part.chromosome_length_bp
        if not np.allclose(
            chromosome_fraction, part.arm_coverage_fraction, atol=1e-12
        ):
            raise ValueError(f"{row.species}: inconsistent chromosome coverage fraction")
        if not (0 <= part.arm_coverage_fraction).all() or not (
            part.arm_coverage_fraction <= 1
        ).all():
            raise ValueError(f"{row.species}: chromosome coverage outside [0, 1]")
        if not np.isfinite(row.max_arm_bp) or row.max_arm_bp < row.median_arm_bp:
            raise ValueError(f"{row.species}: invalid maximum arm length")

    chromosome.to_csv(DATA / "chromosome_arm_coverage.tsv", sep="\t", index=False)
    genome.to_csv(DATA / "genome_summary.tsv", sep="\t", index=False)
    combined_validation = {
        "species_order": SPECIES,
        "assemblies": dict(zip(genome.species.astype(str), genome.assembly)),
        "species_validations": validations,
        "coverage_definition": (
            "Merged union of left and right IR arms only; spacers excluded and "
            "overlapping arm bases counted once."
        ),
        "human_source": "existing T2T-CHM13v2 catalogue; DW-IRF was not rerun",
        "all_checks_passed": True,
    }
    (DATA / "validation.json").write_text(
        json.dumps(combined_validation, indent=2) + "\n"
    )
    print(genome.to_string(index=False))


if __name__ == "__main__":
    main()
