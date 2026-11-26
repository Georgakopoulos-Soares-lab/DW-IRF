"""Build the manuscript figures from retained processed inputs."""
from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--set', choices=('all', 'main', 'supplementary'), default='all')
    parser.add_argument('--artwork-dir', type=Path, help='Directory of original manuscript PNGs')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.set != 'supplementary' and args.artwork_dir is None:
        parser.error('--artwork-dir is required for the main figures')

    def run(script, output, *extra):
        subprocess.run(
            [sys.executable, HERE / script, '--output', output, *extra],
            check=True,
        )

    if args.set != 'supplementary':
        main_output = args.output / 'main'
        run('figure_corrections/build_panels.py', main_output, '--artwork-dir', args.artwork_dir)
        run('figure_corrections/assemble.py', main_output)
    if args.set != 'main':
        run('supplementary_figures/build.py', args.output / 'supplementary')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
