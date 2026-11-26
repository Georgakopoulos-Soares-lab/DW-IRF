"""Regression tests for the sampling-unit and uncertainty corrections."""
from pathlib import Path
import sys
import unittest

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from audit_l1_sampling import concentration_radius, finite_population_interval, hajek, overlap_graph


class SamplingInferenceTests(unittest.TestCase):
    def test_hajek_restores_population_mix(self):
        outcome = np.array([1, 1, 1, 0, 0])
        weight = np.array([30, 30, 30, 5, 5])
        self.assertAlmostEqual(outcome.mean(), .6)
        self.assertAlmostEqual(hajek(outcome, weight), .9)
        self.assertEqual(weight.sum(), 100)

    def test_all_success_stratum_still_has_uncertainty(self):
        frame = pd.DataFrame({'population_N': [1000000], 'sample_n': [8]})
        radius, variance = concentration_radius(frame)
        self.assertGreater(radius, .4)
        self.assertAlmostEqual(variance, 1 / 8)

    def test_census_stratum_has_no_sampling_uncertainty(self):
        frame = pd.DataFrame({'population_N': [8], 'sample_n': [8]})
        self.assertEqual(concentration_radius(frame), (0., 0.))
        self.assertEqual(finite_population_interval(8, 8, 3, .05), (3/8, 3/8))

    def test_exact_intervals_include_unseen_outcomes(self):
        low, high = finite_population_interval(1000, 8, 0, .05)
        self.assertEqual(low, 0)
        self.assertGreater(high, 0)
        low, high = finite_population_interval(1000, 8, 8, .05)
        self.assertLess(low, 1)
        self.assertEqual(high, 1)

    def test_hypergeometric_inversion_has_finite_population_coverage(self):
        N, n, alpha = 8, 3, .05
        intervals = [finite_population_interval(N, n, k, alpha) for k in range(n+1)]
        for K in range(N+1):
            coverage = sum(
                hypergeom.pmf(k, N, K, n)
                for k, (low, high) in enumerate(intervals)
                if low-1e-12 <= K/N <= high+1e-12
            )
            self.assertGreaterEqual(coverage, 1-alpha-1e-12)

    def test_pair_and_shared_arm_units_differ(self):
        frame = pd.DataFrame([
            dict(chrom='chr1', left_start=0, left_end=1000, right_start=5000, right_end=6000),
            dict(chrom='chr1', left_start=10, left_end=1010, right_start=9000, right_end=10000),
            dict(chrom='chr2', left_start=0, left_end=1000, right_start=5000, right_end=6000),
        ])
        pair_clusters, _ = overlap_graph(frame, .8, shared_arm=False)
        arm_clusters, _ = overlap_graph(frame, .8, shared_arm=True)
        self.assertEqual(len(set(pair_clusters)), 3)
        self.assertEqual(len(set(arm_clusters)), 2)

    def test_spanning_interval_overlap_does_not_merge_arms(self):
        frame = pd.DataFrame([
            dict(chrom='chr1', left_start=0, left_end=100, right_start=10000, right_end=10100),
            dict(chrom='chr1', left_start=5000, left_end=5100, right_start=15000, right_end=15100),
        ])
        _, edges = overlap_graph(frame, .8, shared_arm=True)
        self.assertEqual(edges, [])


class SavedAuditChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tests = Path(__file__).resolve().parent
        cls.design = pd.read_csv(tests.parent / 'results/l1_sampling_design.tsv', sep='\t')
        cls.units = pd.read_csv(tests / 'l1_saved_audit_fixture.tsv', sep='\t')

    def test_all_strata_and_exact_draw_recovered(self):
        self.assertEqual(len(self.design), 45)
        self.assertEqual(self.design.population_N.sum(), 10679389)
        self.assertTrue(self.design.sample_n.eq(8).all())
        self.assertEqual(self.units.ir_id.nunique(), 360)
        self.assertTrue(self.units.kind.eq('L1').all())

    def test_weights_reconstruct_to_population_totals(self):
        for age, units in self.units.groupby('age_group'):
            population = self.design.loc[self.design.age_group.eq(age), 'population_N'].sum()
            self.assertAlmostEqual(units.reconstructed_weight.sum(), population)
            self.assertTrue(np.allclose(units.saved_weight, units.reconstructed_weight, rtol=1e-12))

    def test_unresolved_remain_in_denominator(self):
        self.assertEqual(len(self.units), 360)
        self.assertEqual((~self.units.resolved).sum(), 97)
        self.assertEqual(self.units.positive.sum(), 216)
        self.assertTrue(self.units.loc[~self.units.resolved, 'positive'].eq(0).all())

    def test_endpoint_matches_alignment_status_and_family_attribution(self):
        expected = self.units.resolved & self.units.any_L1_joint_focal_fraction.ge(.5)
        self.assertTrue(expected.astype(int).equals(self.units.positive))


if __name__ == '__main__':
    unittest.main()
