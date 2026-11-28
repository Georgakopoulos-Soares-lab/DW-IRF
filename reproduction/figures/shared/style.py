"""Shared publication typography, panel dimensions and visual encodings."""
import os
from pathlib import Path
import tempfile
from collections import defaultdict

os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir()) / 'dwirf-matplotlib'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
PAPER = HERE.parent / 'data'
EXP = ROOT / 'experiments'
BLUE, ORANGE, NULL = '#214e78', '#a7542b', '#77818a'
TEAL, PURPLE, RED = '#187d77', '#6d5688', '#ad4741'
INK, LIGHT, PALE = '#1c2a34', '#d5dce2', '#eef2f5'
WHITE = 'white'
CHR = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']
SPECIES = ['human', 'chimpanzee', 'bonobo', 'gorilla', 'sumatran_orangutan', 'bornean_orangutan', 'siamang']
SPECIES_NAMES = ['Human', 'Chimpanzee', 'Bonobo', 'Gorilla', 'Sumatran orangutan', 'Bornean orangutan', 'Siamang']
SHORT_SPECIES = ['Human', 'Chimpanzee', 'Bonobo', 'Gorilla', 'S. orangutan', 'B. orangutan', 'Siamang']
FONT = 'Arial'
try:
    font_manager.findfont(FONT, fallback_to_default=False)
except ValueError:
    FONT = 'Liberation Sans'
    try:
        font_manager.findfont(FONT, fallback_to_default=False)
    except ValueError:
        FONT = 'DejaVu Sans'
plt.rcParams.update({
    'font.family': FONT, 'font.size': 7, 'text.color': INK,
    'axes.labelsize': 7, 'axes.labelcolor': INK, 'axes.edgecolor': NULL,
    'axes.linewidth': .5, 'axes.spines.top': False, 'axes.spines.right': False,
    'xtick.labelsize': 6.4, 'ytick.labelsize': 6.4, 'xtick.color': INK, 'ytick.color': INK,
    'xtick.major.size': 2.2, 'ytick.major.size': 2.2, 'xtick.major.width': .5,
    'ytick.major.width': .5, 'xtick.major.pad': 2.3, 'ytick.major.pad': 2.3,
    'legend.fontsize': 6.3, 'legend.frameon': False, 'lines.linewidth': .9,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
    'svg.hashsalt': 'DW-IRF-publication', 'figure.facecolor': 'white',
    'axes.unicode_minus': False, 'savefig.dpi': 600,
})

SOURCES = defaultdict(set)
CONTROL = EXP / 'minimal_scientific_controls_20261108' / 'results'
TE = EXP / 'te_architecture_followup_20261123' / 'results'
ENRICH = EXP / 'paper_enrichment_analysis_20260909' / 'results'
SUBSTRATE = EXP / 'ir_substrate_geometry_20260726' / 'results' / 'summary'

def read(panel, path):
    path = Path(path)
    SOURCES[panel].add(str(path.relative_to(ROOT)))
    return pd.read_csv(path, sep=',' if path.suffix == '.csv' else '\t')

def data(panel, analysis, filename):
    return read(panel, PAPER / analysis / 'data' / filename)

def fig(w, h):
    f = plt.figure(figsize=(w/25.4, h/25.4))
    f.mm = (w, h)
    return f

def ax(f, x, y, w, h, **kwargs):
    fw, fh = f.mm
    return f.add_axes([x/fw, 1-(y+h)/fh, w/fw, h/fh], **kwargs)

def label(f, x, y, text, **kw):
    w,h = f.mm
    f.text(x/w, 1-y/h, text, va=kw.pop('va', 'top'), **kw)

def title(f, x, y, text):
    label(f, x, y, text, fontsize=8.1, weight='bold')

def clean(a, left=False):
    a.spines['left'].set_visible(left)
    a.tick_params(axis='y', length=2 if left else 0)

def guide(a, value, axis='x'):
    line = a.axvline if axis == 'x' else a.axhline
    line(value, lw=.62, ls=(0,(2.5,2.5)), color=NULL, zorder=0)

def points(a, x, y, color=BLUE, size=10, **kwargs):
    return a.scatter(x, y, color=color, s=size, zorder=4, linewidths=0, **kwargs)

def estimate(a, x, y, lo, hi, color=BLUE, interval=NULL, horizontal=True):
    if horizontal:
        a.hlines(y, lo, hi, lw=.9, color=interval, zorder=2)
    else:
        a.vlines(x, lo, hi, lw=.9, color=interval, zorder=2)
    points(a, x, y, color)

def folds(a, ticks, axis='x', log=True):
    loc = a.xaxis if axis == 'x' else a.yaxis
    setter = a.set_xscale if axis == 'x' else a.set_yscale
    if log:
        setter('log', base=2)
    loc.set_ticks(ticks)
    loc.set_major_formatter(FuncFormatter(lambda x,_: f'{x:g}×'))
    loc.set_minor_formatter(FuncFormatter(lambda x,_: ''))
    a.tick_params(axis=axis, which='minor', length=0)

def chrom_ticks(a, chroms=CHR, size=5.7):
    a.set_xticks(range(len(chroms)), [c.removeprefix('chr') for c in chroms], fontsize=size)
    a.set_xlim(-.48, len(chroms)-.52)

def as_percent(a, axis='x'):
    (a.xaxis if axis == 'x' else a.yaxis).set_major_formatter(FuncFormatter(lambda x,_: f'{x:g}%'))
