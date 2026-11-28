#!/usr/bin/env python3
"""Run paper-data plotting scripts from one place.

Usage examples:
  python reproduction/figures/data/plotter.py
  python reproduction/figures/data/plotter.py benchmark ir_coverage
  python reproduction/figures/data/plotter.py --list

By default this runs every bundle listed in BUNDLES, in that order. Keep this
file intentionally simple: edit BUNDLES when a bundle is added, removed, or
should run in a different order.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent

# Explicit order is easier to review than filesystem sorting, and lets us keep
# related figure groups near each other.
BUNDLES = [
    "validation",
    "benchmark",
    "curated_chry",
    "ir_catalog",
    "ir_coverage",
    "primate_comparison",
    "primate_longest_ir",
    "primate_case_study",
    "mirror_repeats",
    "ir_context",
    "hprc_inversions",
    "hprc_snv",
    "tcga_sv",
    "tcga_cna",
    "tcga_snv",
    "paired_ir_geometry",
]


def existing_bundles() -> list[str]:
    """Return configured bundles that currently have a plot.py script."""
    found = []
    for bundle in BUNDLES:
        if (ROOT / bundle / "plot.py").exists():
            found.append(bundle)
    return found


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run one or more reproduction/figures/data/*/plot.py scripts."
    )
    parser.add_argument(
        "bundles",
        nargs="*",
        help="Bundle names to run. With none provided, all configured bundles run.",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List configured bundles and exit.",
    )
    parser.add_argument(
        "--keep-going",
        action="store_true",
        help="Continue after a bundle fails, then report all failures at the end.",
    )
    return parser.parse_args()


def run_bundle(bundle: str) -> int:
    """Run one bundle's plot.py and return its process exit code."""
    script = ROOT / bundle / "plot.py"
    if not script.exists():
        print(f"[missing] {bundle}: {script}", file=sys.stderr)
        return 2

    print(f"[plot] {bundle}")
    # Use the current Python interpreter so this works in local, bundled, or
    # cluster Python environments without hard-coding a path.
    completed = subprocess.run([sys.executable, str(script)], cwd=ROOT)
    return completed.returncode


def main() -> int:
    args = parse_args()
    configured = existing_bundles()

    if args.list:
        print("\n".join(configured))
        return 0

    selected = args.bundles or configured
    unknown = [bundle for bundle in selected if bundle not in configured]
    if unknown:
        print("Unknown bundle(s): " + ", ".join(unknown), file=sys.stderr)
        print("Run with --list to see valid bundle names.", file=sys.stderr)
        return 2

    failures = []
    for bundle in selected:
        code = run_bundle(bundle)
        if code:
            failures.append((bundle, code))
            if not args.keep_going:
                break

    if failures:
        print("\nFailed bundle(s):", file=sys.stderr)
        for bundle, code in failures:
            print(f"  {bundle}: exit {code}", file=sys.stderr)
        return 1

    print("\nAll requested plotting scripts completed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
