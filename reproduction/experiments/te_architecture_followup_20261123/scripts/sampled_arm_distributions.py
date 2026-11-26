"""Add explicitly sampled, alignment-supported arm distributions to the geometry summaries."""
import numpy as np
import pandas as pd
from common import EXP,LABELS,table
seq=pd.read_csv(EXP/'results/l1_full_arm_sequence_validation.tsv',sep='\t')
rows=[]
for category,selected in [
    ('paired_focal_aligned_ge1kb_sample',seq[(seq.alignment_status=='supported')&(seq.joint_focal_columns>=1000)]),
    ('paired_any_L1_dominated_sample',seq[seq.sequence_substrate_class=='L1-dominated'])]:
    for label in LABELS:
        p=selected[selected.subfamily==label]
        # Keep only arms with positive focal-label annotation; pair-level totals are also retained.
        values=np.concatenate([(p.left_end-p.left_start)[p.left_bp>0].to_numpy(),(p.right_end-p.right_start)[p.right_bp>0].to_numpy()])
        coordinates={(r.chrom,r.left_start,r.left_end) for r in p.itertuples() if r.left_bp>0}|{(r.chrom,r.right_start,r.right_end) for r in p.itertuples() if r.right_bp>0}
        record=dict(subfamily=label,category=category,arm_occurrences=len(values),representative_loci=len(p),distinct_coordinate_arms=len(coordinates),evidence='stratified sample; descriptive arm statistics; no population expansion')
        if len(values):
            record.update(mean_length=values.mean(),median_length=np.median(values),max_length=values.max(),summed_full_arm_bp=values.sum())
            for name,quantile in [('p10_length',.1),('p25_length',.25),('p75_length',.75),('p90_length',.9)]:record[name]=np.quantile(values,quantile)
            for name,size in [('fraction_ge2kb',2000),('fraction_ge5kb',5000),('fraction_ge10kb',10000),('fraction_ge50kb',50000),('fraction_ge100kb',100000)]:record[name]=np.mean(values>=size)
        rows.append(record)
new=pd.DataFrame(rows);table(new,'l1_sampled_alignment_arm_lengths')
old=pd.read_csv(EXP/'results/l1_subfamily_arm_lengths.tsv',sep='\t')
old=old[~old.category.str.endswith('_sample')]
table(pd.concat([old,new],ignore_index=True,sort=False),'l1_subfamily_arm_lengths')
