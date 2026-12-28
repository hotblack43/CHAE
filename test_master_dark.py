"""Small offline regression tests. No camera access required."""
import unittest

import numpy as np

from make_master_dark import combine, quality


class MasterDarkTests(unittest.TestCase):
    def test_defects_and_transient(self):
        rng = np.random.default_rng(42)
        data = rng.normal(1025, 19, (16, 162, 200)).round().astype(np.uint16)
        data[:, 0, 0] += 500     # persistent hot pixel
        data[:, 0, 1] = 1024     # stuck pixel
        data[0, 2, 2] = 12000   # single-frame spike
        data[::2, 4, 0] += 500  # unstable pixel
        mean, sd, count = combine(data)
        flags, stats = quality(data, mean, sd, count)
        self.assertTrue(flags[0, 0] & 1)
        self.assertTrue(flags[0, 1] & 8)
        self.assertTrue(flags[4, 0] & 2)
        self.assertEqual(count[2, 2], 15)
        self.assertAlmostEqual(mean[2, 2], data[1:, 2, 2].mean(), places=3)
        for plane in stats.values():
            self.assertAlmostEqual(plane["split_rms_ADU"], 9.5, delta=0.6)
            self.assertAlmostEqual(plane["typical_standard_error_ADU"], 4.75, delta=0.4)

    def test_temperature_drift_detectable(self):
        rng = np.random.default_rng(60)
        data = rng.normal(1024, 18, (16, 120, 150)).round().astype(np.uint16)
        data[8:] += 6
        _, stats = quality(data, *combine(data))
        for plane in stats.values():
            self.assertAlmostEqual(plane["median_late_minus_early_ADU"], 6, delta=0.6)
