"""Offline tests. No network, clinical records or installed packages needed."""

import math
import unittest

import reproduce as r


class EvidenceTests(unittest.TestCase):
    def test_release(self):
        lines = r.audit()
        self.assertIn("Memory: 0/8 below 0.05 after Holm adjustment.", lines)
        self.assertIn("Published RNA slopes reproduced: 270/270", lines)

    def test_holm_order_and_ties(self):
        self.assertEqual(r.holm([0.75, 0.01, 0.04, 0.01]), [0.75, 0.04, 0.08, 0.04])
        self.assertEqual(r.holm([1.0, 0.5, 0.5]), [1.0, 1.0, 1.0])
        for bad in (float("nan"), -0.5, 1.5):
            with self.assertRaises(ValueError):
                r.holm([bad])

    def test_direction_and_target_leakage(self):
        up, down = r.signature()
        positive = {g: 2 for g in up}
        negative = {g: 1 for g in down}
        counts = {**positive, **negative}
        expected = math.log2(2.5 / 1.5)
        self.assertAlmostEqual(r.score(counts, 1_000_000), expected)
        self.assertAlmostEqual(r.score({g: 3 - v for g, v in counts.items()}, 1_000_000),
                               -expected)
        # Reallocate from unmodelled genes, holding total depth fixed.
        counts.update(VGF=8000, SCG2=3)
        self.assertAlmostEqual(r.score(counts, 1_000_000), expected)
        self.assertAlmostEqual(r.score({g: 7*v for g, v in counts.items()}, 7_000_000),
                               expected)

    def test_missing_is_different_from_zero(self):
        up, down = r.signature()
        sparse = {g: 0 for g in up[:79] + down}
        with self.assertRaises(ValueError):
            r.score(sparse, 1000)
        sparse[up[79]] = 0
        self.assertEqual(r.score(sparse, 1000), 0.0)

    def test_depth_and_counts(self):
        up, down = r.signature()
        counts = dict.fromkeys(up + down, 2)
        for depth in (0, 399, float("inf")):
            with self.assertRaises(ValueError):
                r.score(counts, depth)
        for bad in (-1, float("nan")):
            with self.assertRaises(ValueError):
                r.score({**counts, up[1]: bad}, 10000)


if __name__ == "__main__":
    unittest.main()
