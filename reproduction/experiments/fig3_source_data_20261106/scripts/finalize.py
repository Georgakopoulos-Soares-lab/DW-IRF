"""Validate shareable source tables and create the requested data-only package."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
from collections import defaultdict
import csv,json,hashlib,shutil,zipfile
import numpy as np
import pandas as pd

EXP=Path(__file__).resolve().parents[1];ROOT=EXP.parents[1];SHARE=EXP/'share'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    sourcehash=json.loads((EXP/'metadata/source_hashes_before.json').read_text())
    assert all(sha(ROOT/k)==v for k,v in sourcehash.items())
    allpoints=pd.read_csv(SHARE/'fig3C_CNA_length_all_source_points.csv',float_precision='round_trip')
    wide=pd.read_csv(SHARE/'fig3C_CNA_length_combined_gain_loss_wide.csv',float_precision='round_trip')
    assert len(allpoints)==72 and len(wide)==5
    for src in sourcehash:
        if 'tcga_cna' not in src:continue
        original=pd.read_csv(ROOT/src,sep='\t',float_precision='round_trip');copy=allpoints[allpoints.source_table==src]
        assert len(original)==len(copy)
        keys=['null_model','cna_type','length_stratum','metric'];original=original.set_index(keys);copy=copy.set_index(keys).reindex(original.index)
        for col in original.columns:
            if pd.api.types.is_numeric_dtype(original[col]):assert np.allclose(original[col],copy[col],equal_nan=True,rtol=1e-12,atol=1e-12)
            else:assert original[col].fillna('').tolist()==copy[col].fillna('').tolist()
    primary=allpoints[(allpoints.cna_type=='all')&(allpoints.length_stratum!='all_lengths')]
    for r in primary.itertuples():
        w=wide[wide.length_stratum==r.length_stratum].iloc[0]
        for col in ['observed_to_expected_ratio','ratio_ci95_low','ratio_ci95_high']:assert np.isclose(w[r.metric+'__'+col],getattr(r,col),rtol=1e-12)
    combined=pd.read_csv(SHARE/'fig3F_SV_combined_orientations.csv',float_precision='round_trip')
    null=pd.read_csv(SHARE/'fig3F_SV_combined_null_iterations.csv',float_precision='round_trip')
    assert len(combined)==2 and len(null)==2000
    # Independent observed aggregation: Python dictionaries, not the matrix weights.
    callsets={int(r['callset_index']):r for r in csv.DictReader((EXP/'inputs/callsets.tsv').open(),delimiter='\t')}
    import gzip
    positives=defaultdict(int)
    with gzip.open(EXP/'inputs/orientation_callset_paired_counts.tsv.gz','rt') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if int(r['iteration'])==0:positives[int(r['callset_index']),r['orientation']]+=int(r['paired_events'])
    with np.load(EXP/'inputs/combined_orientation_ratio_bootstrap.npz') as boots:
        for group,orientations in [('same_sign',['++','--']),('opposite_sign',['+-','-+'])]:
            r=combined[combined.orientation_group==group].iloc[0];by_tumor=defaultdict(list);positive=total=0
            for index,cs in callsets.items():
                denominator=sum(int(cs['events_intra_'+o]) for o in orientations);numerator=sum(positives[index,o] for o in orientations)
                positive+=numerator;total+=denominator
                if denominator:by_tumor[cs['tumor_sample']].append(numerator/denominator)
            observed=np.mean([sum(v)/len(v) for v in by_tumor.values()])
            assert np.isclose(observed,r.observed_tumor_weighted_fraction,rtol=1e-12)
            assert positive==r.observed_pooled_positive_events and total==r.observed_pooled_total_events
            n=null[null.orientation_group==group].sort_values('iteration');assert n.iteration.tolist()==list(range(1,1001))
            values=n.null_tumor_weighted_fraction.to_numpy();lo,hi=np.quantile(values,[.025,.975])
            assert np.isclose(values.mean(),r.null_mean,rtol=1e-12) and np.isclose(np.median(values),r.null_median,rtol=1e-12)
            assert np.allclose([lo,hi],[r.null_p2_5,r.null_p97_5],rtol=1e-12)
            assert np.isclose(observed/values.mean(),r.observed_to_expected_ratio,rtol=1e-12)
            assert len(boots[group])==5000 and np.allclose(np.quantile(boots[group],[.025,.975]),[r.ratio_ci95_low,r.ratio_ci95_high],rtol=1e-12)
            up=(1+(values>=observed).sum())/1001;down=(1+(values<=observed).sum())/1001
            assert np.allclose([up,down,min(1,2*min(up,down))],[r.p_empirical_enrichment,r.p_empirical_depletion,r.p_empirical_two_sided])
    readme='''# Figure 3C and 3F source data

Prepared 6 November 2026. Data only; no figures changed and no enrichment permutations rerun.

## Figure 3C: TCGA CNA enrichment by length

`fig3C_CNA_length_combined_gain_loss_wide.csv` has the five existing length-bin points for all CNAs (gains and losses combined), in plotting order. Each metric has its enrichment ratio and 95% patient-bootstrap CI. Use this for a line plot through the existing points.

`fig3C_CNA_length_all_source_points.csv` preserves all 54 rows from the requested `figures/data/tcga_cna/data/breakpoint_genomewide.tsv`, plus the 18 same-IR paired rows from `paired_genomewide.tsv`. The extra paired source is included because the repository plot `paired_by_length` uses that table. The `source_table`, `metric`, `cna_type` and `length_stratum` columns distinguish every record. Filter `cna_type=all` for gains/losses combined; `all_lengths` rows are whole-cohort summaries, not extra length-axis points. Gain-only and loss-only records are also retained.

There are five length bins, not individual-length estimates. No interpolation, smoothing, extra bins or invented x coordinates are supplied. `length_bin_order` is an ordinal plotting order. Numeric bin bounds and inclusive/exclusive flags retain the original engine's exact definitions: <100 kb; 100 kb–1 Mb inclusive; >1–10 Mb; >10–50 Mb; >50 Mb. Blank upper bound means unbounded; blanks are not zero.

Metric definitions:
- `any_arm_breakpoint`: at least one CNA breakpoint in any IR arm.
- `exactly_one_breakpoint_in_arm`: exactly one of the two breakpoints in an IR arm.
- `both_breakpoints_in_arms`: both breakpoints in arms, inclusive of same-IR opposite-arm pairs.
- `same_ir_paired_arm_breakpoint`: breakpoints in opposite arms of one same IR.

## Figure 3F: TCGA SV paired-arm enrichment by orientation

`fig3F_SV_combined_orientations.csv` (also TSV) is the requested two-category source:
- **Same sign (++ and --)**: first and last categories in the original panel.
- **Opposite signs (+- and -+)**: middle two categories in the original panel.

The statistic remains same-IR opposite-arm breakpoint anchoring among intrachromosomal SV records. Raw BEDPE signs are descriptive orientation groups, not confirmed inversion/deletion/duplication classifications.

For each callset, member-orientation positive counts and denominators were first summed. Each callset rate was then calculated; evaluable callsets were averaged within tumor, and tumor means averaged with equal tumor weight. This is the original aggregation hierarchy. The old four enrichments were not averaged, and pooled event counts are descriptive rather than the estimator used for the figure. Empty callset/group combinations are excluded, not assigned zero rate.

`fig3F_SV_original_four_orientations.csv` provides the four original groups as a reference, recounted at full precision. These reproduce the original table within its six-significant-figure serialization precision.

`fig3F_SV_combined_null_iterations.csv` contains all 1,000 original circular-shift iterations for each combined group. The saved original paired-event records were used; no new IR scan or enrichment simulation was performed. The full central 95% null range is in `null_p2_5` / `null_p97_5`, with percentage versions alongside.

Enrichment = observed tumor-weighted rate / combined circular-null mean. `ratio_ci95_low` / `ratio_ci95_high` are 95% percentile CIs from 5,000 whole-tumor bootstrap resamples, conditional on the fixed combined null mean. These are enrichment CIs. No CI is supplied for the observed event percentage. The bootstrap seeds are 20261106 and 20261107. Directional enrichment/depletion P values and doubled-minimum-tail two-sided P values are supplied with +1 correction. The smallest possible two-sided P with 1,000 shifts is 2/1001.

Fractions are 0–1. Columns ending in `_percent` are 0–100. Ratios are fold enrichment. Counts are integers; missing values remain blank.
'''
    (SHARE/'README.md').write_text(readme)
    # Add the requested combined source alongside the existing four-category table.
    canonical=ROOT/'figures/data/tcga_sv/data/orientation_combined.tsv'
    shutil.copyfile(SHARE/'fig3F_SV_combined_orientations.tsv',canonical)
    validation=dict(status='PASS',Fig3C_all_original_72_rows_preserved=True,Fig3C_wide_points_match_source=True,Fig3F_observed_hierarchy_independently_recomputed=True,Fig3F_original_1000_null_iterations_recovered=True,Fig3F_null_quantiles_ratios_and_P_values_recomputed=True,Fig3F_bootstrap_5000_draw_CIs_recomputed=True,original_source_files_unchanged=all(sha(ROOT/k)==v for k,v in sourcehash.items()),plots_created=0,plots_modified=0,canonical_combined_source=str(canonical.relative_to(ROOT)),canonical_sha256=sha(canonical))
    (EXP/'metadata/final_validation.json').write_text(json.dumps(validation,indent=2)+'\n')
    archive=EXP/'fig3C_fig3F_source_data_20261106.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(SHARE.iterdir()):
            if p.is_file():z.write(p,p.name)
    (EXP/'README.md').write_text('Share `fig3C_fig3F_source_data_20261106.zip`. See `share/README.md` for definitions and uncertainty. Scripts reproduce a data-only export from the existing sources; the canonical combined table is `figures/data/tcga_sv/data/orientation_combined.tsv`. All figures and previous source tables were left unchanged.\n\nOrder: export_saved_orientation_counts.py on Vista → prepare_source_data.py with bundled scientific Python → export_tables.mjs with bundled artifact-tool → finalize.py with bundled scientific Python.\n')
    print(json.dumps(validation,indent=2));print('Share archive:',archive,'bytes',archive.stat().st_size)
if __name__=='__main__':main()
