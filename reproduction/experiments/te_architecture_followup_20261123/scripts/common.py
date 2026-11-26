"""Shared coordinates and interval operations, reusing the completed TE-age methods."""
from pathlib import Path
import sys

EXP = Path(__file__).resolve().parents[1]
ROOT = EXP.parents[1]
OLD = ROOT / 'experiments/te_subfamily_age_ir_20261115'
GEOM = ROOT / 'experiments/ir_substrate_geometry_20260726'
sys.path.insert(0, str(OLD / 'scripts'))
from base import merge, intersect, bp, bed, Index, SIZE, ARM, CS
import pandas as pd

SIZES = {c: int(n) for c, n in (line.split() for line in SIZE.read_text().splitlines()) if c in [f'chr{i}' for i in range(1,23)] + ['chrX','chrY']}
MANIFEST = pd.read_csv(OLD / 'subfamily_age_manifest.tsv', sep='\t')
LABELS = MANIFEST.query("family == 'L1' and ordinal == ordinal").sort_values('ordinal').subfamily.tolist()
assert len(LABELS) == 15


def table(frame, name):
    frame.to_csv(EXP / 'results' / f'{name}.tsv', sep='\t', index=False, na_rep='NA')
