"""Reuse the completed unique-base SD partitions for the original retained-arm mask."""
import pandas as pd
import numpy as np
from common import EXP,OLD,LABELS,table
source=pd.read_csv(OLD/'results/subfamily_arm_enrichment.tsv',sep='\t')
source=source[(source.family=='L1')&source.subfamily.isin(LABELS)&(source.universe=='all_primary')&(source.spacer_set=='all_spacers')]
wide=source.pivot(index='subfamily',columns='context',values='overlap_bp').reindex(LABELS)
assert np.array_equal((wide.sd+wide.non_sd).to_numpy(),wide['all'].to_numpy())
result=wide[['all','sd','non_sd']].rename(columns={'all':'focal_IR_bp','sd':'focal_IR_bp_inside_SD','non_sd':'focal_IR_bp_outside_SD'}).reset_index()
result['fraction_focal_IR_bp_inside_SD']=result.focal_IR_bp_inside_SD/result.focal_IR_bp
result['frame']='original all-retained DW-IRF merged arm union'
result['source']='experiments/te_subfamily_age_ir_20261115/results/subfamily_arm_enrichment.tsv'
table(result,'l1_segmental_duplication_contribution')
