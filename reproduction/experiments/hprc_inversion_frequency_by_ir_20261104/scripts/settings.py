"""All new files, including caches and logs, stay in this experiment."""
import sys
sys.dont_write_bytecode=True
import os
from pathlib import Path
EXP=Path(__file__).resolve().parents[1]
ROOT=EXP.parents[1]
BROAD=ROOT/'experiments/hprc_r2_pav_inversion_ir_broad_20261010'
OLD=ROOT/'experiments/hprc_r2_pav_inversion_ir_enrichment_chm13v2_20260912'
for folder in ['scripts','results','plots','logs','metadata','cache']:(EXP/folder).mkdir(exist_ok=True)
os.environ['MPLCONFIGDIR']=str(EXP/'cache/matplotlib')
os.environ['XDG_CACHE_HOME']=str(EXP/'cache')
N=231
SEED=20261104
CATEGORIES=['no_ir','ir_not_paired','same_ir_paired']
LABELS={'no_ir':'No IR-arm association','ir_not_paired':'IR-associated, not same-IR paired','same_ir_paired':'Same-IR paired arms'}
