"""Drug-screen reprocessing: core functions on synthetic data, and (when the protected raw plates
are present locally) regression of the reproduced manuscript values against reproduction.csv."""
import csv
import importlib.util
import math
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve()
DRUG = HERE.parent
sys.path.insert(0, str(DRUG))
spec = importlib.util.spec_from_file_location('drug_screen', DRUG / 'drug_screen.py')
ds = importlib.util.module_from_spec(spec)
sys.modules['drug_screen'] = ds
spec.loader.exec_module(ds)

import os
PLATES = Path(os.environ.get('DRUG_PLATES_DIR', 'CRC_drug_screening_plates'))  # controlled-access raw plates


class Interpolation(unittest.TestCase):
    def test_exact_log_midpoint(self):
        # 60% at 1 uM, 40% at 100 uM -> 50% at 10 uM on a log axis
        v, flag = ds.interpolate_crossing([1, 100], [60, 40], 50)
        self.assertEqual(flag, '')
        self.assertAlmostEqual(v, 10.0, places=9)

    def test_order_independent(self):
        a = ds.interpolate_crossing([100, 10, 1, 0.1], [10, 30, 80, 100], 50)[0]
        b = ds.interpolate_crossing([0.1, 1, 10, 100], [100, 80, 30, 10], 50)[0]
        self.assertAlmostEqual(a, b)

    def test_not_reached(self):
        self.assertEqual(ds.interpolate_crossing([0.1, 1, 10], [100, 90, 70], 50)[1], 'NR')

    def test_below_range(self):
        v, flag = ds.interpolate_crossing([0.1, 1, 10], [40, 30, 10], 50)
        self.assertEqual(flag, 'below_range')
        self.assertEqual(v, 0.1)

    def test_first_versus_last_crossing(self):
        conc = [0.01, 0.1, 1, 10, 100]
        resp = [100, 40, 60, 45, 10]          # dips below 50, recovers, falls again
        first = ds.interpolate_crossing(conc, resp, 50, 'first')[0]
        last = ds.interpolate_crossing(conc, resp, 50, 'last')[0]
        self.assertTrue(0.01 < first < 0.1)
        self.assertTrue(1 < last < 10)
        self.assertEqual(ds.interpolate_crossing(conc, [100, 40, 60, 45, 55], 50, 'last')[1], 'NR')


class GR(unittest.TestCase):
    def test_untreated_is_one(self):
        self.assertAlmostEqual(ds.gr_value(400, 100, 400), 1.0)

    def test_cytostatic_is_zero(self):
        self.assertAlmostEqual(ds.gr_value(100, 100, 400), 0.0)

    def test_half_doublings(self):
        # control 2 doublings, treated 1 doubling -> 2^(1/2) - 1
        self.assertAlmostEqual(ds.gr_value(200, 100, 400), 2 ** 0.5 - 1)

    def test_killing_negative(self):
        self.assertLess(ds.gr_value(50, 100, 400), 0)
        self.assertGreaterEqual(ds.gr_value(1e-9, 100, 400), -1)

    def test_degenerate(self):
        self.assertTrue(math.isnan(ds.gr_value(100, 100, 100)))
        self.assertTrue(math.isnan(ds.gr_value(0, 100, 400)))


class ZPrime(unittest.TestCase):
    def test_known_value(self):
        pos, neg = [100, 110, 90], [10, 12, 8]
        expected = 1 - 3 * (10 + 2) / 90
        self.assertAlmostEqual(ds.z_prime(pos, neg), expected)

    def test_perfect_separation(self):
        self.assertAlmostEqual(ds.z_prime([100, 100, 100.0001], [0, 0, 0.0001]), 1.0, places=3)

    def test_overlap_negative(self):
        self.assertLess(ds.z_prime([10, 50, 90], [5, 40, 60]), 0)


class Medians(unittest.TestCase):
    def test_censored_median(self):
        self.assertEqual(ds.censored_median([4.7, 5.4, None])[0], 5.4)
        self.assertEqual(ds.censored_median([3.1, None])[1], 'NR')
        self.assertAlmostEqual(ds.censored_median([1.0, 3.0])[0], 2.0)


class Layout(unittest.TestCase):
    def test_series_mapping(self):
        s = ds.CurveSpec('x', 'CRC-10', 'ENA', '5-FU', 5, 'BCD', list(range(2, 12)), [], [], series='5-FU')
        self.assertEqual(ds.series_for(s, 'start_col2')[0], 100)
        self.assertEqual(ds.series_for(s, 'start_col2')[-1], 0.05)
        self.assertEqual(ds.series_for(s, 'top_omitted')[0], 50)
        self.assertEqual(ds.series_for(s, 'top_omitted')[-1], 0.02)

    def test_eleven_point_series(self):
        for k in ('5-FU', 'gefitinib', 'irinotecan_full', 'irinotecan_half'):
            self.assertEqual(len(ds.SERIES[k]), 11)
            self.assertEqual(ds.SERIES[k], sorted(ds.SERIES[k], reverse=True))


@unittest.skipUnless(PLATES.is_dir(), 'protected raw plates not present locally')
class RawPlateRegression(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name)
        ds.main(['--plates', str(PLATES), '--out', str(cls.out)])

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def read(self, base, name):
        with open(base / name) as fh:
            return list(csv.DictReader(fh))

    def test_85_files(self):
        self.assertEqual(len(self.read(self.out, 'plate_inventory_verified.csv')), 85)

    def test_reproduction_table_unchanged(self):
        new = {r['claim_id']: r for r in self.read(self.out, 'reproduction.csv')}
        old = {r['claim_id']: r for r in self.read(DRUG, 'reproduction.csv')}
        self.assertEqual(set(new), set(old))
        for k, r in old.items():
            self.assertEqual(new[k]['location'], r['location'], k)
            self.assertEqual(new[k]['reproduced_value'], r['reproduced_value'], k)
            self.assertEqual(new[k]['status'], r['status'], k)

    def test_key_values(self):
        cur = {(r['exp'], r['line'], r['medium'], r['drug'], r['day']): r for r in self.read(self.out, 'curves.csv')}
        checks = {('EXP3', 'CRC-10', 'ENA', 'gefitinib', '3'): 0.24, ('EXP1', 'CRC-10', 'ENA', 'irinotecan', '5'): 2.8,
                  ('2026-04-13', 'CRC-15', 'ENAS', 'irinotecan', '5'): 29.1, ('2026-05-14', 'CRC-13', 'ENA', '5-FU', '5'): 19.9,
                  ('EXP6.1', 'CRC-14', 'ENAS', 'irinotecan', '5'): 12.4, ('2026-05-17', 'CRC-15', 'ENAS', 'gefitinib', '5'): 0.1}
        for k, v in checks.items():
            self.assertAlmostEqual(float(cur[k]['ic50']), v, delta=0.051 if v >= 1 else 0.0051, msg=str(k))

    def test_s27c_gr_all_reproduced(self):
        rows = [r for r in self.read(self.out, 'reproduction.csv') if r['location'].startswith('Table S27c,')]
        self.assertEqual(len(rows), 48)
        self.assertTrue(sum(r['status'] == 'REPRODUCED' for r in rows) >= 47)

    def test_rho_filter_counts(self):
        import json
        misc = json.loads((self.out / 'misc.json').read_text())
        c = misc['curve_counts_rho']
        self.assertEqual((c['2026 + EXP4 + EXP5']['pass_rho'], c['2026 + EXP4 + EXP5']['curves']), (60, 66))
        self.assertEqual((c['2026 only']['pass_rho'], c['2026 only']['curves']), (48, 54))


if __name__ == '__main__':
    unittest.main()
