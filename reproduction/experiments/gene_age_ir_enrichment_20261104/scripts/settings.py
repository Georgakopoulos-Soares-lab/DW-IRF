import sys
sys.dont_write_bytecode=True
import os
from pathlib import Path
EXP=Path(__file__).resolve().parents[1]
ROOT=EXP.parents[1]
for name in ['data','metadata','results','plots','cache','logs']:(EXP/name).mkdir(exist_ok=True)
os.environ['MPLCONFIGDIR']=str(EXP/'cache/matplotlib')
os.environ['XDG_CACHE_HOME']=str(EXP/'cache')
os.environ['TMPDIR']=str(EXP/'cache')
GFF=ROOT/'data/t2t_hs1/annotations/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz'
IR_BED=ROOT/'experiments/paper_enrichment_analysis_20260909/results/t2t_chm13_ir_arms.ir_arms.merged.bed'
SIZES=ROOT/'experiments/hprc_r2_pav_inversion_ir_broad_20261010/metadata/chm13v2.chrom.sizes.txt'
CHROMS=['chr'+str(i) for i in range(1,23)]+['chrX','chrY']
CLASSES=['ancient','eukaryote','metazoan','vertebrate','mammal','primate']
LABELS=['Ancient / cellular','Eukaryote','Metazoan','Vertebrate','Mammal','Primate']
SEED=20261104
