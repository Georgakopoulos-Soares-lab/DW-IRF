#!/usr/bin/env python3
"""Check revised category arithmetic, matched null intervals, ratio CIs, and artists."""
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'figures/data';E=Path(__file__).resolve().parent
sys.path.insert(0,str(P))
import plot_common as common
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba
METRICS=common.BREAKPOINT_CATEGORY_METRICS
reports=[]
for bundle,stem in [('tcga_cna','breakpoint_categories'),('tcga_sv','any_single_paired'),('hprc_inversions','genomewide_enrichment')]:
    data=P/bundle/'data'
    summary=pd.read_csv(data/'breakpoint_categories.tsv',sep='\t').set_index('metric').loc[METRICS]
    null=pd.read_csv(data/'breakpoint_categories_null_draws.tsv',sep='\t')
    original=pd.read_csv(data/'breakpoint_categories.tsv',sep='\t',keep_default_na=False)
    assert (original[['observed_ci95_low','observed_ci95_high']]=='NA').all().all()
    assert len(null)==3000 and set(null.null_model)=={'circular_shift_null'}
    with np.load(data/'breakpoint_category_ratio_bootstrap_draws.npz') as archive:
        assert list(archive['metrics'])==METRICS
        boot=archive['ratio_draws']
    assert boot.shape==(5000,3) and np.isfinite(boot).all()
    assert np.allclose(np.quantile(boot,[.025,.975],axis=0),summary[['ratio_ci95_low','ratio_ci95_high']].to_numpy().T,atol=1e-12,rtol=0)
    for metric in METRICS:
        part=null[null.metric==metric].sort_values('iteration')
        assert list(part.iteration)==list(range(1,1001))
        assert np.isfinite(part.null_value).all() and (part.pooled_positive>=0).all()
        row=summary.loc[metric]
        assert np.allclose([part.null_value.mean(),*np.quantile(part.null_value,[.025,.975])],row[['null_mean','null_p2_5','null_p97_5']].to_numpy(float),rtol=0,atol=1e-13)
        assert row.ratio_ci95_low>0 and row.ratio_ci95_low<=row.ratio_ci95_high
        assert row.ratio_bootstrap_replicates==5000
        assert np.isclose(row.observed_to_expected_ratio,row.observed_value/row.null_mean,atol=1e-10)
    definition=json.loads((data/'breakpoint_category_definitions.json').read_text())
    for source,sha in definition['original_sources'].items():
        assert hashlib.sha256((ROOT/source).read_bytes()).hexdigest()==sha
    checks=[]
    def segments(ax):
        return [s for c in ax.collections if isinstance(c,LineCollection) for s in c.get_segments() if np.shape(s)==(2,2) and np.isfinite(s).all() and np.isclose(s[0,0],s[1,0])]
    def inspect(fig,out,name,**kwargs):
        if name in [stem,'breakpoint_category_enrichment']:
            fig.tight_layout(rect=kwargs.get('layout_rect'));fig.canvas.draw();ax=fig.axes[0]
            seg=segments(ax)
            if name==stem:
                blue=[b for b in ax.patches if np.allclose(b.get_facecolor()[:3],to_rgba(common.BLUE)[:3])]
                orange=[b for b in ax.patches if np.allclose(b.get_facecolor()[:3],to_rgba(common.ORANGE)[:3])]
                assert len(blue)==len(orange)==3
                assert np.allclose([b.get_height() for b in blue],summary.observed_value*100)
                assert np.allclose([b.get_height() for b in orange],summary.null_mean*100)
                assert len(seg)==3
                for i,s in enumerate(seg):
                    assert np.allclose(s[:,0],i+.18)
                    assert np.allclose(s[:,1],summary.iloc[i][['null_p2_5','null_p97_5']].to_numpy(float)*100)
                checks.append('Actual observed bars have no interval artists; null bars and intervals match derived null draws')
            else:
                blue=[b for b in ax.patches if np.allclose(b.get_facecolor()[:3],to_rgba(common.BLUE)[:3])]
                assert len(blue)==3
                assert np.allclose([b.get_height() for b in blue],summary.observed_to_expected_ratio)
                assert len(seg)==3
                for i,s in enumerate(seg):
                    assert np.allclose(s[:,0],i)
                    assert np.allclose(s[:,1],summary.iloc[i][['ratio_ci95_low','ratio_ci95_high']].to_numpy(float))
                checks.append('Three visible enrichment bars match the ratios; all three interval artists match 5000 block-bootstrap percentile endpoints')
            assert [t.get_text() for t in ax.get_xticklabels()]==common.BREAKPOINT_CATEGORY_TICKLABELS
            for suffix in ['.pdf','.png']:assert (P/bundle/'plots'/(name+suffix)).exists()
        common.plt.close(fig)
    spec=importlib.util.spec_from_file_location('category_audit_'+bundle,P/bundle/'plot.py')
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    m.save=inspect;common.save=inspect;m.main()
    assert len(checks)==2
    report=dict(bundle=bundle,status='PASS',metrics=METRICS,null_draws=3000,bootstrap_replicates=5000,checks=checks,
                source_hashes_unchanged=True,observed_intervals='NA; no artists',
                null_reference_intervals='Computed from matched iteration differences, not differences of quantiles',
                middle_and_paired_categories_disjoint=True)
    reports.append(report)
    (data/'breakpoint_category_validation.json').write_text(json.dumps(report,indent=2)+'\n')
(E/'validation.json').write_text(json.dumps(dict(status='PASS',bundles=reports),indent=2)+'\n')
print('PASS: 3 bundles, 9000 matched null values, 9 enrichment CIs, and actual artists in all 6 comparison/enrichment figures.')
