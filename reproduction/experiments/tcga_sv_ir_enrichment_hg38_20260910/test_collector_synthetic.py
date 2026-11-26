#!/usr/bin/env python3
"""End-to-end synthetic test for the compact collector."""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
import sys
import tempfile
from pathlib import Path


CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
METRICS = [
    "any_arm_breakpoint",
    "neither_breakpoint_in_arm",
    "exactly_one_breakpoint_in_arm",
    "both_breakpoints_in_arms",
]


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def write_gzip(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as handle:
        handle.write(text)


def main() -> int:
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix="sv_ir_collect_test_") as tmp_name:
        tmp = Path(tmp_name)
        exp = tmp / "exp"
        broad_dir = exp / "results" / "raw" / "broad"
        paired_dir = exp / "results" / "raw" / "paired"
        callset_header = (
            "callset_index\tfile_id\tfilename\ttumor_index\ttumor_sample\tnormal_sample\tcase_id\tproject_id\t"
            "tumor_tissue_type\tnormal_tissue_type\ttumor_descriptor\tnormal_descriptor\t"
            "tumor_specimen_type\tnormal_specimen_type\tmanifest_md5\tmanifest_size_bytes\t"
            "callsets_for_tumor\tevents_all\tevents_intra_++\tevents_intra_+-\tevents_intra_-+\t"
            "events_intra_--\tevents_intra_unknown\tevents_inter_++\tevents_inter_+-\t"
            "events_inter_-+\tevents_inter_--\tevents_inter_unknown\n"
        )
        callset_rows = (
            "0\tf0\tf0.bedpe\t0\tt0\tn0\tc0\tp0\tTumor\tNormal\tPrimary\tNA\tSolid\tBlood\tm0\t10\t2\t2\t0\t2\t0\t0\t0\t0\t0\t0\t0\n"
            "1\tf1\tf1.bedpe\t0\tt0\tn0\tc0\tp0\tTumor\tNormal\tPrimary\tNA\tSolid\tBlood\tm1\t10\t2\t2\t0\t2\t0\t0\t0\t0\t0\t0\t0\n"
            "2\tf2\tf2.bedpe\t1\tt1\tn1\tc1\tp0\tTumor\tNormal\tPrimary\tNA\tSolid\tBlood\tm2\t10\t1\t2\t0\t2\t0\t0\t0\t0\t0\t0\t0\n"
        )
        write(exp / "derived" / "callsets.tsv", callset_header + callset_rows)
        event_header = "event_index\tcallset_index\tsource_line\tchrom1\tpos1\tchrom2\tpos2\tstrand1\tstrand2\talt1\talt2\torientation\tchrom_relation\tsource_type\tfilter\n"
        event_rows = (
            "0\t2\t2\tchr1\t110\tchr1\t480\t+\t-\tA[chr1:480[\t]chr1:110]T\t+-\tintra\tBND\tPASS\n"
            "1\t2\t3\tchr1\t130\tchr1\t490\t+\t-\tA[chr1:490[\t]chr1:130]T\t+-\tintra\tBND\tPASS\n"
        )
        write(exp / "derived" / "events.tsv", event_header + event_rows)
        write(exp / "metadata" / "input_files.tsv", "input_type\tpath\taccess\ntcga_sv_bedpe\t/corral/test\tread_in_place\n")
        write(exp / "metadata" / "sample_mapping.tsv", callset_header + callset_rows)
        write(exp / "metadata" / "prepare_summary.json", json.dumps({"source_type_counts": {"BND": 2}, "exact_duplicate_rows_removed": 0}))
        smoke = "check\tstatus\tdetail\n" + "".join(
            f"{check}\tPASS\tsynthetic\n" for check in (
                "breakpoint_pairs_linked", "intrachromosomal_separation_preserved",
                "interchromosomal_pairs_preserved", "orientation_fields_unchanged",
                "pairing_null_arms_fixed", "random_seed_reproducibility",
            )
        )
        write(exp / "smoke" / "validation.tsv", smoke)

        broad_header = (
            "model\titeration\tseed\tscope\tscope_population\torientation_stratum\tmetric\t"
            "tumor_weighted_value\tevaluable_tumors\tpooled_positive_events\tpooled_total_events\n"
        )
        broad_rows = []
        for model, iteration, value in (("observed", 0, 0.5), ("circular_shift_null", 1, 0.25)):
            for scope in ["genome"] + CHROMS:
                for metric in METRICS:
                    metric_value = 1 - value if metric == "neither_breakpoint_in_arm" else value
                    broad_rows.append(
                        f"{model}\t{iteration}\t{20260910 + iteration}\t{scope}\tpopulation\tall\t{metric}\t"
                        f"{metric_value}\t2\t{2 if model == 'observed' else 1}\t6\n"
                    )
            for orientation in ("++", "+-", "-+", "--", "interchromosomal", "unknown"):
                for metric in METRICS:
                    metric_value = 1 - value if metric == "neither_breakpoint_in_arm" else value
                    broad_rows.append(
                        f"{model}\t{iteration}\t{20260910 + iteration}\tgenome\tpopulation\t{orientation}\t{metric}\t"
                        f"{metric_value}\t2\t1\t3\n"
                    )
        write(broad_dir / "observed_and_null.tsv", broad_header + "".join(broad_rows))
        file_header = "callset_index\torientation_stratum\tmetric\tpositive_events\ttotal_events\tevent_rate\n"
        file_rows = []
        for callset, positive in ((0, 0), (1, 0), (2, 2)):
            for metric in METRICS:
                count = 6 - positive if metric == "neither_breakpoint_in_arm" else positive
                file_rows.append(f"{callset}\tall\t{metric}\t{count}\t6\t{count / 6}\n")
        write(broad_dir / "file_level_observed.tsv", file_header + "".join(file_rows))

        stats_header = (
            "model\titeration\tseed\tchrom\torientation_stratum\tmetric\t"
            "tumor_weighted_genome_contribution\ttumor_weighted_chrom_value\t"
            "evaluable_tumors_genome\tevaluable_tumors_chrom\tpooled_positive_events\t"
            "pooled_total_events_global\tpooled_total_events_chrom\n"
        )
        d_header = "model\titeration\tseed\tchrom\tevent_index\tcallset_index\torientation_stratum\td_homology_min\n"
        for chrom_index, chrom in enumerate(CHROMS):
            circular_rows = []
            pairing_rows = []
            for model, iteration, contribution in (("observed", 0, 1 / 48), ("circular_shift_null", 1, 1 / 96)):
                circular_rows.append(
                    f"{model}\t{iteration}\t{20260910 + iteration}\t{chrom}\tall\tsame_ir_paired_arm_breakpoint\t"
                    f"{contribution}\t0.5\t2\t2\t{2 if chrom == 'chr1' else 0}\t6\t6\n"
                )
            pairing_rows.append(
                f"ir_pairing_null\t1\t{920260911 + chrom_index * 1000003}\t{chrom}\tall\t"
                "same_ir_paired_arm_breakpoint\t0.0104166667\t0.25\t2\t2\t1\t6\t6\n"
            )
            write(paired_dir / f"circular.{chrom}.1_1.stats.tsv", stats_header + "".join(circular_rows))
            write(paired_dir / f"pairing.{chrom}.1_1.stats.tsv", stats_header + "".join(pairing_rows))
            d_circular = d_header
            d_pairing = d_header
            if chrom == "chr1":
                d_circular += "observed\t0\t20260910\tchr1\t0\t2\t+-\t0.01\nobserved\t0\t20260910\tchr1\t1\t2\t+-\t0.21\n"
                d_circular += "circular_shift_null\t1\t20260911\tchr1\t0\t2\t+-\t0.20\n"
                d_pairing += "ir_pairing_null\t1\t920260911\tchr1\t0\t2\t+-\t0.30\n"
            write_gzip(paired_dir / f"circular.{chrom}.1_1.d.tsv.gz", d_circular)
            write_gzip(paired_dir / f"pairing.{chrom}.1_1.d.tsv.gz", d_pairing)
        write(
            paired_dir / "observed.chr1.file.tsv",
            "chrom\tcallset_index\torientation_stratum\tpaired_events\ttotal_events_chrom\nchr1\t2\tall\t2\t2\n",
        )
        write(
            paired_dir / "observed.chr1.mapping.tsv",
            "chrom\tevent_index\tcallset_index\tsource_line\tstrand1\tstrand2\talt1\talt2\t"
            "ir_index\tir_catalog_id\tleft_start\tleft_end\tright_start\tright_end\t"
            "left_breakpoint\tright_breakpoint\tu_left\tu_right_reversed\td_homology\tis_min_for_event\n"
            "chr1\t0\t2\t2\t+\t-\tA[chr1:480[\t]chr1:110]T\t0\tir0\t100\t199\t400\t499\t110\t480\t0.10\t0.19\t0.09\t1\n"
            "chr1\t1\t2\t3\t+\t-\tA[chr1:490[\t]chr1:130]T\t0\tir0\t100\t199\t400\t499\t130\t490\t0.30\t0.09\t0.21\t1\n",
        )

        out = tmp / "compact"
        subprocess.run([
            sys.executable, root / "collect_sv_ir_enrichment.py",
            "--exp-dir", exp,
            "--out-dir", out,
            "--expected-callsets", "3",
            "--expected-tumors", "2",
            "--full-metadata-tumors", "2",
            "--manifest-files", "3",
            "--circular-iterations", "1",
            "--pairing-iterations", "1",
        ], check=True)
        expected_results = {
            "any_arm_breakpoint_enrichment.tsv", "single_arm_breakpoint_enrichment.tsv",
            "paired_arm_breakpoint_enrichment.tsv", "homologous_offset_enrichment.tsv",
            "orientation_stratified_enrichment.tsv", "sv_ir_mapping.tsv",
            "circular_shift_null_summary.tsv", "pairing_null_summary.tsv",
        }
        if {path.name for path in (out / "results").iterdir()} != expected_results:
            raise AssertionError("Unexpected compact result files")
        validation = list(csv.DictReader((out / "metadata" / "validation_summary.tsv").open(), delimiter="\t"))
        if not validation or any(row["status"] != "PASS" for row in validation):
            raise AssertionError(validation)
        plots = tmp / "plots"
        subprocess.run([
            sys.executable, root / "plot_sv_ir_enrichment.py",
            "--results-dir", out / "results",
            "--out-dir", plots,
        ], check=True)
        expected_plots = {
            f"{stem}.{suffix}"
            for stem in (
                "any_single_paired_arm_enrichment", "paired_arm_observed_vs_null",
                "homologous_offset_observed_vs_null", "orientation_stratified_enrichment",
            )
            for suffix in ("pdf", "png")
        }
        if {path.name for path in plots.iterdir()} != expected_plots:
            raise AssertionError("Unexpected plot outputs")

        for path in paired_dir.glob("pairing.*"):
            path.unlink()
        skip_out = tmp / "compact_skip_pairing"
        subprocess.run([
            sys.executable, root / "collect_sv_ir_enrichment.py",
            "--exp-dir", exp,
            "--out-dir", skip_out,
            "--expected-callsets", "3",
            "--expected-tumors", "2",
            "--full-metadata-tumors", "2",
            "--manifest-files", "3",
            "--circular-iterations", "1",
            "--pairing-iterations", "0",
        ], check=True)
        pairing_summary = list(csv.DictReader(
            (skip_out / "results" / "pairing_null_summary.tsv").open(), delimiter="\t"
        ))
        if len(pairing_summary) != 1 or pairing_summary[0]["status"] != "SKIPPED":
            raise AssertionError(pairing_summary)
        skip_validation = list(csv.DictReader(
            (skip_out / "metadata" / "validation_summary.tsv").open(), delimiter="\t"
        ))
        if not skip_validation or any(row["status"] != "PASS" for row in skip_validation):
            raise AssertionError(skip_validation)
        skip_plots = tmp / "plots_skip_pairing"
        subprocess.run([
            sys.executable, root / "plot_sv_ir_enrichment.py",
            "--results-dir", skip_out / "results",
            "--out-dir", skip_plots,
        ], check=True)
        if {path.name for path in skip_plots.iterdir()} != expected_plots:
            raise AssertionError("Unexpected pairing-skip plot outputs")
    print("synthetic collector test: PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
