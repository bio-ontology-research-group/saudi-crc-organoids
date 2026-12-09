"""Unit tests for the independent Raman re-analysis building blocks
(reproducibility/raman/raman_common.py). Synthetic data only.

Run: python3 -m unittest reproducibility/tests/test_raman.py -v
"""
import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import raman_common as rc  # noqa: E402


class CliffsDelta(unittest.TestCase):
    def test_complete_separation(self):
        self.assertEqual(rc.cliffs_delta([5, 6, 7], [1, 2]), 1.0)
        self.assertEqual(rc.cliffs_delta([1, 2], [5, 6, 7]), -1.0)

    def test_ties_and_partial(self):
        # pairs: (1,1)=tie, (1,2)<, (3,1)>, (3,2)> -> (2-1)/4
        self.assertAlmostEqual(rc.cliffs_delta([1, 3], [1, 2]), 0.25)

    def test_relation_to_u(self):
        rng = np.random.default_rng(0)
        a, b = rng.normal(size=9), rng.normal(0.5, size=7)
        from scipy.stats import mannwhitneyu
        u = mannwhitneyu(a, b).statistic
        self.assertAlmostEqual(rc.cliffs_delta(a, b), 2 * u / (a.size * b.size) - 1)


class BenjaminiHochberg(unittest.TestCase):
    def test_known_values(self):
        p = [0.01, 0.04, 0.03, 0.005]
        # sorted 0.005,0.01,0.03,0.04 -> 0.02,0.02,0.04,0.04
        np.testing.assert_allclose(rc.bh(p), [0.02, 0.04, 0.04, 0.02])

    def test_monotone_capped_and_nan(self):
        q = rc.bh([0.9, np.nan, 0.8, 0.95])
        self.assertTrue(np.isnan(q[1]))
        self.assertTrue(np.all(q[~np.isnan(q)] <= 1.0))
        np.testing.assert_allclose(q[[0, 2, 3]], [0.95, 0.95, 0.95])


class Baseline(unittest.TestCase):
    def test_recovers_polynomial_background(self):
        x = rc.GRID
        t = (x - 1100) / 750
        bg = 2.0 + 0.8 * t - 0.5 * t ** 2 + 0.3 * t ** 3
        peaks = rc.voigt_profile(x, 1.5, 1003, 3, 2) + rc.voigt_profile(x, 1.0, 1450, 8, 4)
        corr, base = rc.iterative_poly_baseline(x, bg + peaks, 5, 30)
        self.assertTrue(np.all(corr >= 0))
        far = np.abs(x - 1003) > 60
        far &= np.abs(x - 1450) > 100
        self.assertLess(np.max(np.abs(corr[far])), 0.05)
        self.assertAlmostEqual(corr[np.argmin(np.abs(x - 1003))], 1.5, delta=0.1)

    def test_thirty_iterations_min_rule(self):
        x = np.linspace(0, 1, 50)
        y = np.ones(50)
        y[25] = 10
        corr, base = rc.iterative_poly_baseline(x, y, 5, 30)
        self.assertAlmostEqual(corr[25], 9.0, delta=0.6)


class Voigt(unittest.TestCase):
    def test_limits_and_height(self):
        x = np.linspace(-50, 50, 20001)
        g = rc.voigt_profile(x, 2.0, 0.0, 3.0, 1e-9)
        np.testing.assert_allclose(g, 2.0 * np.exp(-x ** 2 / 18.0), atol=1e-6)
        lor = rc.voigt_profile(x, 1.0, 0.0, 1e-4, 2.0)
        np.testing.assert_allclose(lor, 4.0 / (x ** 2 + 4.0), atol=1e-3)
        self.assertAlmostEqual(rc.voigt_profile(np.array([7.0]), 3.3, 7.0, 2.0, 1.5)[0], 3.3)

    def test_area_and_fwhm(self):
        x = np.linspace(-4000, 4000, 800001)
        v = rc.voigt_profile(x, 1.7, 0.0, 4.0, 3.0)
        area = np.trapezoid(v, x) if hasattr(np, 'trapezoid') else np.trapz(v, x)
        self.assertAlmostEqual(area / rc.voigt_area(1.7, 4.0, 3.0), 1.0, delta=2e-3)
        half = x[v >= 0.85]
        fw = half.max() - half.min()
        self.assertAlmostEqual(fw, rc.voigt_fwhm(4.0, 3.0), delta=0.03)

    def test_single_fit_recovers_centre(self):
        x = np.arange(700, 800, 3.9)
        y = rc.voigt_profile(x, 1.0, 748.3, 4.0, 3.0) + 0.1 + 0.001 * (x - 748)
        r = rc.fit_single_voigt(x, y, 748.0)
        self.assertAlmostEqual(r['cen'], 748.3, delta=0.01)


class Normalisation(unittest.TestCase):
    def test_unit_area(self):
        x = rc.GRID
        y = rc.voigt_profile(x, 1, 1000, 10, 5) + 0.2
        z = rc.area_normalise(x, y)
        area = np.trapezoid(z, x) if hasattr(np, 'trapezoid') else np.trapz(z, x)
        self.assertAlmostEqual(area, 1.0, places=10)
        self.assertEqual(x.size, 751)

    def test_total_intensity(self):
        a = np.abs(np.random.default_rng(1).normal(size=(1024, 5))).astype(np.float32)
        np.testing.assert_allclose(rc.normalise_total(a).sum(axis=0), 1.0, rtol=1e-5)


class MannWhitneyFloor(unittest.TestCase):
    def test_exact_floors(self):
        self.assertAlmostEqual(rc.mwu_min_p(14, 3), 2 / 680)      # 0.00294
        self.assertAlmostEqual(rc.mwu_min_p(16, 4), 2 / 4845)     # 0.000413
        self.assertNotAlmostEqual(rc.mwu_min_p(14, 3), 0.048, places=3)

    def test_floor_attained_by_scipy_exact(self):
        a, b = np.arange(14) + 10.0, np.array([1.0, 2.0, 3.0])
        self.assertAlmostEqual(rc.mwu_p(a, b, method='exact'), rc.mwu_min_p(14, 3))
        a, b = np.arange(16) + 10.0, np.arange(4) * 1.0
        self.assertAlmostEqual(rc.mwu_p(a, b, method='exact'), rc.mwu_min_p(16, 4))


class Pipeline(unittest.TestCase):
    def test_cosmic_ray_and_background(self):
        rng = np.random.default_rng(3)
        wn = np.linspace(80, 3955, 1024)
        base = 800 + 0.1 * wn
        cube = rng.poisson(np.tile(base[:, None], (1, 100))).astype(np.float32)
        cube[400, 55] += 3000
        clean, n = rc.cosmic_ray_removal(cube, (10, 10))
        self.assertGreaterEqual(n, 1)
        self.assertLess(clean[400, 55], 1000)
        sub = rc.shape_background(clean)
        self.assertTrue(np.all(sub >= 0))
        # flat opening sits on the lower noise envelope: residual pedestal of a few sigma
        self.assertLess(float(np.median(sub)), 4 * math.sqrt(float(base.mean())))

    def test_kmeans_l1_deterministic(self):
        rng = np.random.default_rng(4)
        X = np.vstack([rng.normal(0, .1, (50, 8)), rng.normal(3, .1, (30, 8))]).astype(np.float32)
        l1, _, _ = rc.kmeans_l1(X, 2)
        l2, _, _ = rc.kmeans_l1(X, 2)
        np.testing.assert_array_equal(l1, l2)
        self.assertEqual(sorted(np.bincount(l1).tolist()), [30, 50])


if __name__ == '__main__':
    unittest.main()
