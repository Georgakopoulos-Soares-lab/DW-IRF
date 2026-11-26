#!/usr/bin/env python3
"""Lightweight DW-IRF validation checks.

These tests avoid depending on biological output. They validate the runner
contract and the lagged-window history semantics that replace the old
0..D+W plus filter-after-lookup implementation.
"""
from __future__ import annotations

import json
import random
import shutil
import subprocess
import tempfile
from collections import defaultdict, deque
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
RUNNER = ROOT / "algorithms" / "DW-IRF" / "run_dw_irf.py"
FASTA = ROOT / "examples" / "perfect.fa"


def run_dw_irf(*args: str) -> dict:
    out = Path(tempfile.mkdtemp(prefix="dw_irf_test_"))
    try:
        cmd = [str(RUNNER), "--fasta", str(FASTA), "--out-dir", str(out), *args]
        subprocess.run(cmd, cwd=ROOT, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        return json.loads((out / "dw_irf_metadata.json").read_text())
    finally:
        shutil.rmtree(out, ignore_errors=True)


def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def brute_force_pairs(seq: str, k: int, D: int, W: int) -> list[tuple[int, int, str]]:
    pairs = []
    lower = D - W
    upper = D + W
    for i in range(k - 1, len(seq)):
        seed = seq[i - k + 1:i + 1]
        target = rc(seed)
        for j in range(k - 1, i):
            d = i - j
            if lower <= d <= upper and seq[j - k + 1:j + 1] == target:
                pairs.append((i, j, seed))
    return pairs


def lagged_pairs(seq: str, k: int, D: int, W: int) -> list[tuple[int, int, str]]:
    pairs = []
    buckets: dict[str, deque[int]] = defaultdict(deque)
    lower = max(1, D - W)
    upper = D + W
    for i in range(k - 1, len(seq)):
        exit_pos = i - upper - 1
        if exit_pos >= k - 1:
            old = seq[exit_pos - k + 1:exit_pos + 1]
            if buckets[old] and buckets[old][0] == exit_pos:
                buckets[old].popleft()
            else:
                try:
                    buckets[old].remove(exit_pos)
                except ValueError:
                    pass
        enter_pos = i - lower
        if k - 1 <= enter_pos < i:
            buckets[seq[enter_pos - k + 1:enter_pos + 1]].append(enter_pos)
        seed = seq[i - k + 1:i + 1]
        for j in buckets[rc(seed)]:
            d = i - j
            assert D - W <= d <= D + W
            pairs.append((i, j, seed))
    return pairs


def test_runner_defaults() -> None:
    meta = run_dw_irf("--D", "5000", "--no-build")
    assert meta["tuple_index"] == 3
    assert meta["tuple_index_meaning"] == "t7"
    assert meta["interval_size"] == 1200
    assert meta["W"] == 1200
    assert meta["distance_window"] == [3800, 6200]
    assert meta["history_mode"] == "lagged_window"
    assert meta["legacy_size_loop_filters"] == "disabled"


def test_d_zero_uses_effective_positive_distance_window() -> None:
    meta = run_dw_irf("--D", "0", "--W", "1200", "--no-build")
    assert meta["D"] == 0
    assert meta["distance_window_requested"] == [-1200, 1200]
    assert meta["distance_window_effective"] == [1, 1200]
    assert meta["distance_window"] == [1, 1200]


def test_w_defaults_to_interval_size() -> None:
    meta = run_dw_irf("--D", "5000", "--interval-size", "2400", "--no-build")
    assert meta["interval_size"] == 2400
    assert meta["W"] == 2400
    meta = run_dw_irf("--D", "5000", "--interval-size", "2400", "--W", "5000", "--no-build")
    assert meta["interval_size"] == 2400
    assert meta["W"] == 5000


def test_dw_irf_disables_legacy_size_loop_filters() -> None:
    meta = run_dw_irf("--D", "2000000", "--W", "1200", "--no-build")
    assert meta["legacy_size_loop_filters"] == "disabled"
    assert "2000000" not in meta["irf_args"]
    assert "1600000" not in meta["irf_args"]


def test_alignment_sequence_output_is_permanently_disabled() -> None:
    meta = run_dw_irf("--D", "5000")
    assert meta["alignment_sequence_output"] == "disabled"
    assert meta["output_mode"] == "coordinates_and_metrics_only"

    source = (ROOT / "algorithms" / "DW-IRF" / "full_source" / "align.h").read_text()
    alignment_body = source.split("void print_alignment(void)", 1)[1].split(
        "/******************** flanking sequence", 1
    )[0]
    flanking_body = source.split("void print_flanking_sequence(int flank_length)", 1)[1].split(
        "/*******************************************************************/", 1
    )[0]
    assert "fputc(" not in alignment_body
    assert "fputc(" not in flanking_body

    run_source = (ROOT / "algorithms" / "DW-IRF" / "full_source" / "irfrun.h").read_text()
    data_body = run_source.split("void    MakeDataFile(", 1)[1].split(
        "void MakeMaskedFile(", 1
    )[0]
    assert "Sequence[charcount]" not in data_body


def test_lagged_history_membership() -> None:
    D = 10
    W = 2
    i = 30
    active = [j for j in range(0, i) if D - W <= i - j <= D + W]
    assert active == [18, 19, 20, 21, 22]


def test_lagged_equivalence_to_filter_after_lookup() -> None:
    random.seed(7)
    seq = "".join(random.choice("ACGT") for _ in range(250))
    # Plant a few reverse-complement seeds so the test is not vacuous.
    seq = seq[:80] + "ACGTACG" + seq[87:140] + rc("ACGTACG") + seq[147:]
    for D, W in [(10, 2), (25, 5), (50, 10)]:
        assert lagged_pairs(seq, 7, D, W) == brute_force_pairs(seq, 7, D, W)


def main() -> None:
    test_runner_defaults()
    test_d_zero_uses_effective_positive_distance_window()
    test_w_defaults_to_interval_size()
    test_dw_irf_disables_legacy_size_loop_filters()
    test_alignment_sequence_output_is_permanently_disabled()
    test_lagged_history_membership()
    test_lagged_equivalence_to_filter_after_lookup()
    print("DW-IRF lagged-history validation tests passed")


if __name__ == "__main__":
    main()
