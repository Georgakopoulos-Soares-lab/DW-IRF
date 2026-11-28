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
    parser.add_argument('--artwork-dir', type=Path, help='Optional directory of original manuscript PNGs')
    parser.add_argument('--output', type=Path, default=HERE.parents[1] / 'results/figures')
    args = parser.parse_args()

    def run(script, output, *extra):
        subprocess.run(
            [sys.executable, HERE / script, '--output', output, *extra],
            check=True,
        )

    if args.set != 'supplementary':
        main_output = args.output / 'main'
        artwork = ('--artwork-dir', args.artwork_dir.resolve()) if args.artwork_dir else ()
        run('main/panels.py', main_output, *artwork)
        run('main/assemble.py', main_output)
    if args.set != 'main':
        run('supplementary/build.py', args.output / 'supplementary')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
