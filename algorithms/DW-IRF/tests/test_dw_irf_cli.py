"""Exercise the public runner and the local multi-worker sweep on small inputs."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[3]
CORE = ROOT / "algorithms" / "DW-IRF"
RUNNER = [sys.executable, str(CORE / "run_dw_irf.py")]
EXPECTED = {
    "perfect": "32 271 240 412 651 240 140 100.0000 0.0000 480 54.5833 45.4167 54.5833 45.4167 0.0000 683 683",
    "imperfect": "32 271 240 412 651 240 140 97.9167 0.0000 435 53.9583 46.0417 54.0426 45.9574 0.0000 683 683",
    "long_spacer": "32 271 240 12272 12511 240 12000 100.0000 0.0000 480 54.5833 45.4167 54.5833 45.4167 0.0000 12543 12543",
}


class DwirfCLI(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["make", "-C", str(CORE / "full_source")], check=True)

    def run_cli(self, fasta, output, d, *args, check=True):
        return subprocess.run(
            [*RUNNER, "--fasta", str(fasta), "--out-dir", str(output), "--D", str(d),
             "--W", "25", "--interval-size", "100", "--no-build", *args],
            check=check, capture_output=True, text=True,
        )

    def test_examples_and_native_coordinates(self):
        with tempfile.TemporaryDirectory(prefix="dwirf test ") as directory:
            root = Path(directory)
            for case, record in EXPECTED.items():
                with self.subTest(case=case):
                    output = root / "new" / case
                    d = 12240 if case == "long_spacer" else 380
                    self.run_cli(ROOT / "examples" / f"{case}.fa", output, d)
                    records = (output / "dw_irf.stdout.txt").read_text().splitlines()
                    self.assertEqual(records, [f"@{case}", record])
                    metadata = json.loads((output / "dw_irf_metadata.json").read_text())
                    self.assertEqual(metadata["distance_window_effective"], [d - 25, d + 25])

    def test_help_and_invalid_inputs(self):
        for command in (RUNNER, [str(CORE / "full_source" / "dw_irf")]):
            result = subprocess.run([*command, "--help"], check=True, capture_output=True, text=True)
            self.assertIn("use", (result.stdout + result.stderr).lower())
        with tempfile.TemporaryDirectory(prefix="dwirf-invalid-") as directory:
            root = Path(directory)
            fixture = ROOT / "examples" / "perfect.fa"
            result = self.run_cli(root / "missing.fa", root / "missing-output", 380, check=False)
            self.assertEqual(result.returncode, 2)
            self.assertIn("FASTA", result.stderr)
            self.assertFalse((root / "missing-output").exists())
            for options in (
                ("--timeout-seconds", "nan"),
                ("--", "2", "7"),
                ("--", "9999999999", "7", "7", "80", "10", "50"),
            ):
                result = self.run_cli(fixture, root / "invalid", 380, *options, check=False)
                self.assertNotEqual(result.returncode, 0)
            malformed = root / "malformed.fa"
            malformed.write_text("ACGT\n")
            result = self.run_cli(malformed, root / "bad-format", 380, check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("FASTA format", (root / "bad-format" / "dw_irf.stderr.txt").read_text())

    def test_two_distance_workers_and_deduplication(self):
        with tempfile.TemporaryDirectory(prefix="dwirf-sweep-") as directory:
            scratch = Path(directory)
            for workers in (1, 2):
                output = scratch / f"workers-{workers}"
                env = dict(os.environ, CHROM="perfect", FASTA=str(ROOT / "examples" / "perfect.fa"),
                           D_START="379", D_END="380", D_STEP="1", W="25", INTERVAL_SIZE="100",
                           MIN_REPORT_ARM="100", DW_IRF_SCRATCH_ROOT=str(scratch), OUTPUT_ROOT=str(output),
                           RUN_PARALLELISM=str(workers), DW_IRF_MAX_CONCURRENT_D=str(workers),
                           DW_IRF_MIN_FREE_SCRATCH_GB="0", DW_IRF_SHARED_MMAP_MAX_RECORDS="3000",
                           DW_IRF_SHARED_IR_CACHE_MMAP_PATH="", PYTHON=sys.executable)
                subprocess.run(
                    ["bash", str(CORE / "tacc" / "run_dense_parallel_shared_cache.sh")],
                    env=env, check=True, capture_output=True, text=True,
                )
                summary = json.loads((output / "post_alignout_filter" / "compact_filter_summary.json").read_text())
                self.assertEqual(summary["successful_runs"], 2)
                self.assertEqual(summary["contained_filtered_final_count"], 1)
                # The shared cache may suppress a duplicate before postprocessing.
                self.assertIn(summary["exact_duplicates_removed"], (0, 1))
                table = output / "post_alignout_filter" / "tables" / "all_arm100_contained_filtered_compact.tsv"
                with table.open() as handle:
                    rows = list(csv.DictReader(handle, delimiter="\t"))
                self.assertEqual(len(rows), 1)
                self.assertEqual([rows[0][key] for key in ("left_start", "left_end", "right_start", "right_end")],
                                 ["32", "271", "412", "651"])
            duplicate_distances = scratch / "duplicate-distances.txt"
            duplicate_distances.write_text("380\n380\n")
            env.update(D_VALUES_FILE=str(duplicate_distances), OUTPUT_ROOT=str(scratch / "invalid"))
            invalid = subprocess.run(
                ["bash", str(CORE / "tacc" / "run_dense_parallel_shared_cache.sh")],
                env=env, capture_output=True, text=True,
            )
            self.assertNotEqual(invalid.returncode, 0)
            self.assertIn("unique non-negative integer distances", invalid.stderr)


if __name__ == "__main__":
    unittest.main()
