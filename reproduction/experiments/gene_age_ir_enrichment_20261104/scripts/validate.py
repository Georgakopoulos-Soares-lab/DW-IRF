"""Check exported statistics, model score equations and source protections."""
import sys
sys.dont_write_bytecode=True
from settings import *
import json,hashlib
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

def main():
    genes=pd.read_csv(EXP/'results/gene_level_ir_overlap.tsv',sep='\t',dtype={'gene_id':str});result=pd.read_csv(EXP/'results/gene_age_ir_enrichment.tsv',sep='\t');reg=pd.read_csv(EXP/'results/gene_age_regression.tsv',sep='\t');null=np.load(EXP/'data/circular_shift_null.npz')
    assert genes.annotation_gene_id.is_unique and genes.gene_id.is_unique
    assert genes.IR_overlap_bp.between(0,genes.gene_length_bp).all()
    assert np.array_equal(genes.IR_overlap_bp>=1,genes.has_ir_overlap)
    assert np.array_equal(genes.IR_overlap_bp>=100,genes.has_ir_overlap_100bp)
    assert np.array_equal(100*genes.IR_overlap_bp>=genes.gene_length_bp,genes.has_ir_overlap_1pct)
    assert null['overlap_bp'].shape==(1000,12) and null['offsets'].shape==(1000,24)
    for r in result.itertuples():
        k=np.flatnonzero((null['cohort']==r.cohort)&(null['age_class']==r.broad_age_class));assert len(k)==1;values=null['overlap_bp'][:,k[0]]
        data=genes[(genes.broad_age_class==r.broad_age_class)&(genes.is_protein_coding if r.cohort=='protein_coding' else True)]
        assert len(data)==r.n_genes
        assert int(data.gene_length_bp.sum())==r.total_gene_body_bp
        assert int(data.IR_overlap_bp.sum())==r.summed_per_gene_IR_overlap_bp
        assert int(data.has_ir_overlap.sum())==r.genes_with_any_IR_overlap
        assert np.isclose(values.mean(),r.null_mean_bp)
        assert np.allclose(np.quantile(values,[.025,.5,.975]),[r.null_q025_bp,r.null_median_bp,r.null_q975_bp])
        assert np.isclose(r.observed_IR_overlap_bp/values.mean(),r.observed_expected_ratio)
        upper=(1+(values>=r.observed_IR_overlap_bp).sum())/1001;lower=(1+(values<=r.observed_IR_overlap_bp).sum())/1001
        assert np.isclose(r.empirical_p_two_sided,min(1,2*min(upper,lower)))
    for cohort in ['protein_coding','all_age_annotated']:
        x=result[result.cohort==cohort];assert np.allclose(multipletests(x.empirical_p_two_sided,method='fdr_bh')[1],x.p_BH_six_age_classes)
    # Independently verify every ordered logistic model's score, curvature,
    # coefficients-to-odds conversion, and 95% interval computation.
    checked=0
    for (cohort,threshold,model),part in reg[reg.model!='categorical_age_length_adjusted'].groupby(['cohort','threshold','model']):
        data=genes[genes.is_protein_coding].copy() if cohort=='protein_coding' else genes.copy();terms=['const','ordered_age_index']+(['log10_gene_length_bp']if model=='age_length_adjusted' else [])
        beta=part.set_index('term').loc[terms].coefficient.to_numpy();X=np.c_[np.ones(len(data)),data.ordered_age_index]
        if model=='age_length_adjusted':X=np.c_[X,np.log10(data.gene_length_bp)]
        y=data[threshold].astype(int).to_numpy();mu=expit(X@beta);score=X.T@(y-mu);assert np.max(np.abs(score))<1e-4
        covariance=np.linalg.inv(X.T@((mu*(1-mu))[:,None]*X));se=np.sqrt(np.diag(covariance));export=part.set_index('term').loc[terms]
        assert np.allclose(se,export.standard_error,rtol=1e-5)
        assert np.allclose(np.exp(beta),export.odds_ratio)
        assert np.allclose(np.exp(beta-norm.ppf(.975)*se),export.ci95_low,rtol=1e-5)
        assert np.allclose(np.exp(beta+norm.ppf(.975)*se),export.ci95_high,rtol=1e-5)
        checked+=1
    for stem in ['gene_age_ir_enrichment','gene_age_gene_overlap']:
        for ext in ['png','pdf']:assert (EXP/f'plots/{stem}.{ext}').stat().st_size>1000
    source=pd.read_csv(EXP/'metadata/source_manifest.tsv',sep='\t')
    for r in source.itertuples():
        p=Path(r.path);h=hashlib.sha256()
        with p.open('rb') as f:
            for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
        assert h.hexdigest()==r.sha256,r.path
    frozen=json.loads((EXP/'metadata/age_mapping_freeze.json').read_text());assert hashlib.sha256((EXP/'data/age_class_mapping.tsv').read_bytes()).hexdigest()==frozen['sha256']
    checks=dict(validation_status='PASS',gene_identifiers_unique=True,all_exported_thresholds_recomputed=True,all_null_quantiles_expected_ratios_and_P_values_recomputed=True,BH_values_recomputed=True,ordered_logistic_models_checked_against_score_and_Fisher_information=checked,source_hashes_unchanged=True,frozen_age_mapping_unchanged=True,all_required_figures_present=True)
    (EXP/'metadata/export_validation.json').write_text(json.dumps(checks,indent=2)+'\n');print(json.dumps(checks,indent=2),flush=True)
if __name__=='__main__':main()
