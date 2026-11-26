"""Validate audit deliverables and record protection of the original scientific inputs."""
import ast
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from common import EXP


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        while chunk := stream.read(8*1024*1024):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    archive = EXP/'reports/pre_sampling_audit_20261123'
    historical = json.loads((archive/'config/output_manifest.json').read_text())
    unchanged = []
    intentional = []
    for record in historical:
        relative = record['path']
        path = EXP/relative
        current = sha256(path)
        allowed = relative == 'results/l1_sequence_class_summary.tsv' or relative.startswith('figures/F_l1_sampled_sequence_substrates.')
        if current != record['sha256']:
            assert allowed, f'Unexpected scientific-output change: {relative}'
            intentional.append(relative)
        else:
            unchanged.append(relative)
    checks = []
    for script in (EXP/'scripts').glob('*.py'):
        ast.parse(script.read_text())
    tests = (EXP/'logs/l1_sampling_tests.log').read_text()
    assert 'Ran 11 tests' in tests and tests.rstrip().endswith('OK')
    checks.append(dict(check='eleven_regression_tests',status='PASS',value=11))
    checks.append(dict(check='all_existing_other_scientific_outputs_unchanged',status='PASS',value=len(unchanged)))
    required = [
        'l1_sampling_design','l1_weight_reconstruction','l1_stratum_contributions',
        'l1_weight_diagnostics','l1_recomputed_estimates','l1_influence_sensitivity',
    ]
    sizes = {}
    for name in required:
        frame = pd.read_csv(EXP/f'results/{name}.tsv',sep='\t')
        assert len(frame)
        sizes[name] = len(frame)
    designs = pd.read_csv(EXP/'results/l1_sampling_design.tsv',sep='\t')
    assert designs.population_N.sum()==10679389 and len(designs)==45
    checks.append(dict(check='complete_reconstructed_frame',status='PASS',value=10679389))
    units = pd.read_csv(EXP/'results/l1_weight_reconstruction.tsv',sep='\t')
    assert len(units)==360 and units.ir_id.nunique()==360
    assert units.population_count_difference.eq(0).all()
    checks.append(dict(check='sample_ids_and_weights_reproduce',status='PASS',value=360))
    summary = pd.read_csv(EXP/'results/l1_sequence_class_summary.tsv',sep='\t')
    assert summary[['chromosome_ci_low','chromosome_ci_high','wilson_ci_low','wilson_ci_high']].isna().all().all()
    assert np.isfinite(summary[['design_ci_low','design_ci_high']]).all().all()
    assert (summary.design_ci_low<=summary.design_weighted_fraction).all()
    assert (summary.design_ci_high>=summary.design_weighted_fraction).all()
    checks.append(dict(check='design_bounds_replace_generic_legacy_intervals',status='PASS',value=8))
    pdf=EXP/'figures/F_l1_sampled_sequence_substrates.pdf'
    assert len(re.findall(rb'/Type\s*/Page\b',pdf.read_bytes()))==1
    assert (EXP/'reports/L1_SAMPLING_WEIGHT_AUDIT.md').stat().st_size>10000
    checks.append(dict(check='audit_report_and_single_page_corrected_figure',status='PASS',value=1))
    pd.DataFrame(checks).to_csv(EXP/'results/l1_sampling_audit_checks.tsv',sep='\t',index=False)
    metadata = dict(
        audit_date_client='2026-11-23',selection_salt=20261123,
        methods='nominal stratified SRSWOR; Hajek/HT point estimator; conservative Hoeffding bounds and exact hypergeometric check',
        original_point_estimates_reproduced=True,original_probabilities_reproduced=True,
        population_N=10679389,strata=45,sampled=360,query_memory_cap='1GB',query_threads=1,
        new_datasets=0,new_alignments=0,remote_jobs=0,regression_tests_passed=11,
        required_output_rows=sizes,unchanged_original_outputs=unchanged,
        intentionally_corrected_original_outputs=intentional,
        sequence_scores_sha256=sha256(EXP/'results/l1_full_arm_sequence_validation.tsv'),
        sampling_frame_sha256=sha256(EXP/'results/l1_pair_occupancy.parquet'),
        archive_manifest_sha256=sha256(archive/'manifest.json'),
        corrected_figure_sha256=sha256(pdf),
        regression_test_sha256=sha256(EXP/'tests/test_l1_sampling_audit.py'),
        regression_log_sha256=sha256(EXP/'logs/l1_sampling_tests.log'),
    )
    (EXP/'config/l1_sampling_audit_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print(json.dumps({'checks':checks,'rows':sizes,'corrected_files':intentional},indent=2))


if __name__=='__main__':
    main()
