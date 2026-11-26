#!/usr/bin/env python3
"""Minimal 2bit chromosome-size and FASTA extractor for primary assemblies."""

from __future__ import annotations

import argparse
import bisect
import struct
import textwrap
from pathlib import Path


BASES = b"TCAG"
SIG = 0x1A412743
SIG_SWAP = 0x4327411A


class TwoBit:
    def __init__(self, path: Path):
        self.path = path
        self.handle = path.open("rb")
        sig = struct.unpack(">I", self.handle.read(4))[0]
        if sig == SIG:
            self.endian = ">"
        elif sig == SIG_SWAP:
            self.endian = "<"
        else:
            raise ValueError(f"{path} is not a 2bit file")
        version, seq_count, _reserved = self._unpack("III")
        if version != 0:
            raise ValueError(f"Unsupported 2bit version {version} in {path}")
        self.index = {}
        for _ in range(seq_count):
            name_len = self.handle.read(1)[0]
            name = self.handle.read(name_len).decode("ascii")
            offset = self._unpack("I")[0]
            self.index[name] = offset

    def _unpack(self, fmt: str):
        size = struct.calcsize(self.endian + fmt)
        return struct.unpack(self.endian + fmt, self.handle.read(size))

    def _read_array(self, count: int):
        if count == 0:
            return []
        return list(self._unpack("I" * count))

    def records(self):
        for name in self.index:
            yield name, self.metadata(name)["dna_size"]

    def metadata(self, name: str):
        if name not in self.index:
            raise KeyError(name)
        self.handle.seek(self.index[name])
        dna_size = self._unpack("I")[0]
        n_count = self._unpack("I")[0]
        n_starts = self._read_array(n_count)
        n_sizes = self._read_array(n_count)
        mask_count = self._unpack("I")[0]
        _mask_starts = self._read_array(mask_count)
        _mask_sizes = self._read_array(mask_count)
        _reserved = self._unpack("I")[0]
        packed_offset = self.handle.tell()
        return {
            "dna_size": dna_size,
            "n_blocks": list(zip(n_starts, n_sizes)),
            "packed_offset": packed_offset,
        }

    def sequence_chunk(self, meta, start: int, end: int):
        byte_start = start // 4
        byte_end = (end + 3) // 4
        self.handle.seek(meta["packed_offset"] + byte_start)
        packed = self.handle.read(byte_end - byte_start)
        seq = bytearray(end - start)
        for i, pos in enumerate(range(start, end)):
            byte = packed[(pos // 4) - byte_start]
            shift = (3 - (pos % 4)) * 2
            seq[i] = BASES[(byte >> shift) & 3]
        n_starts = [n_start for n_start, _n_size in meta["n_blocks"]]
        idx = max(0, bisect.bisect_right(n_starts, start) - 1)
        while idx < len(meta["n_blocks"]):
            n_start, n_size = meta["n_blocks"][idx]
            n_end = n_start + n_size
            if n_start >= end:
                break
            if n_end > start:
                ov_start = max(start, n_start) - start
                ov_end = min(end, n_end) - start
                seq[ov_start:ov_end] = b"N" * (ov_end - ov_start)
            idx += 1
        return bytes(seq)

    def write_fasta(self, name: str, out_path: Path, line_width: int = 80, chunk_size: int = 262144):
        meta = self.metadata(name)
        with out_path.open("wb") as out:
            out.write(f">{name}\n".encode())
            pending = b""
            for start in range(0, meta["dna_size"], chunk_size):
                end = min(meta["dna_size"], start + chunk_size)
                pending += self.sequence_chunk(meta, start, end)
                full = len(pending) // line_width * line_width
                for offset in range(0, full, line_width):
                    out.write(pending[offset : offset + line_width] + b"\n")
                pending = pending[full:]
            if pending:
                out.write(pending + b"\n")


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="cmd", required=True)
    p_sizes = sub.add_parser("sizes")
    p_sizes.add_argument("twobit", type=Path)
    p_extract = sub.add_parser("extract")
    p_extract.add_argument("twobit", type=Path)
    p_extract.add_argument("chrom")
    p_extract.add_argument("out_fasta", type=Path)
    args = parser.parse_args()

    tb = TwoBit(args.twobit)
    if args.cmd == "sizes":
      for name, length in tb.records():
          print(f"{name}\t{length}")
    else:
      tb.write_fasta(args.chrom, args.out_fasta)


if __name__ == "__main__":
    main()
