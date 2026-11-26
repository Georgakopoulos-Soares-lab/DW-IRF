#!/usr/bin/env python3
"""Prepare annotation tracks for IR substrate/geometry analysis."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def run(cmd: list[str]) -> None:
    print("[prepare_annotations] " + " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def parse_rmsk_name(raw: str) -> tuple[str, str, str]:
    if "#" not in raw:
        return raw, "Unknown", "unknown"
    name, rest = raw.split("#", 1)
    if "/" in rest:
        rep_class, rep_family = rest.split("/", 1)
    else:
        rep_class, rep_family = rest, "unknown"
    return name or "unknown", rep_class or "Unknown", rep_family or "unknown"


def convert_rmsk(chrom: str, bigbed: Path, converter: Path, out_dir: Path) -> None:
    raw = out_dir / f"{chrom}.rmsk.raw.bed"
    simple = out_dir / f"{chrom}.rmsk.simple.bed"
    run([str(converter), f"-chrom={chrom}", str(bigbed), str(raw)])
    with raw.open() as inp, simple.open("w") as out:
        for line in inp:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            rep_name, rep_class, rep_family = parse_rmsk_name(fields[3])
            out.write(
                "\t".join(
                    [
                        fields[0],
                        fields[1],
                        fields[2],
                        rep_name,
                        rep_class,
                        rep_family,
                        fields[5],
                    ]
                )
                + "\n"
            )
    raw.unlink()


def convert_sedef(chrom: str, bigbed: Path, converter: Path, out_dir: Path) -> None:
    raw = out_dir / f"{chrom}.sedef.raw.bed"
    pairs = out_dir / f"{chrom}.sedef.pairs.tsv"
    blocks = out_dir / f"{chrom}.sedef.blocks.bed"
    run([str(converter), f"-chrom={chrom}", str(bigbed), str(raw)])
    with raw.open() as inp, pairs.open("w") as pair_out, blocks.open("w") as block_out:
        pair_out.write(
            "\t".join(
                [
                    "block1_chrom",
                    "block1_start",
                    "block1_end",
                    "block1_strand",
                    "block2_chrom",
                    "block2_start",
                    "block2_end",
                    "block2_strand",
                    "name",
                    "identity_like",
                ]
            )
            + "\n"
        )
        for line in inp:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 24:
                continue
            b1 = (fields[0], fields[1], fields[2], fields[5])
            b2 = (fields[9], fields[10], fields[11], fields[13])
            name = fields[3]
            identity_like = fields[23]
            pair_out.write("\t".join([*b1, *b2, name, identity_like]) + "\n")
            block_out.write("\t".join([b1[0], b1[1], b1[2], name, b1[3]]) + "\n")
            if b2[0] == chrom:
                block_out.write("\t".join([b2[0], b2[1], b2[2], name, b2[3]]) + "\n")
    raw.unlink()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--rmsk-bigbed", type=Path, required=True)
    parser.add_argument("--sedef-bigbed", type=Path, required=True)
    parser.add_argument("--bigbedtobed", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--chroms", nargs="*", default=CHROMS)
    args = parser.parse_args()

    rmsk_dir = args.out_dir / "repeatmasker_by_chrom"
    sedef_dir = args.out_dir / "sedef_by_chrom"
    rmsk_dir.mkdir(parents=True, exist_ok=True)
    sedef_dir.mkdir(parents=True, exist_ok=True)

    for chrom in args.chroms:
        convert_rmsk(chrom, args.rmsk_bigbed, args.bigbedtobed, rmsk_dir)
        convert_sedef(chrom, args.sedef_bigbed, args.bigbedtobed, sedef_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
