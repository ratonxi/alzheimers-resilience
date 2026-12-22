"""Offline checks for the fixed-nuclei experiment."""
from pathlib import Path
import importlib.util
import unittest

PATH = Path(__file__).resolve().parents[1] / "studies/molecule-retention/audit.py"
SPEC = importlib.util.spec_from_file_location("check_thinning", PATH)
CHECK = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CHECK)


class FixedNuclei(unittest.TestCase):
    def test_examples(self):
        self.assertEqual(CHECK.probability(2, 0, .5), .25)
        self.assertEqual(CHECK.probability(2, 1, .5), .125)
        self.assertEqual(CHECK.probability(1, 0, 1), 0)
        self.assertEqual(CHECK.probability(5, 0, 1), 1)
        self.assertEqual(CHECK.probability(5, 1, 1), 0)
        for args in [(1, 0, 1.2), (-2, 0, 1), (3, .5, 1)]:
            with self.assertRaises(ValueError):
                CHECK.probability(*args)

    def test_published_changes(self):
        totals, people = CHECK.audit()
        rows = [r for r in totals if float(r["rate"]) == .5]
        self.assertEqual(sum(int(r["original"]) for r in rows), 635933)
        self.assertEqual(round(sum(float(r["gained"]) for r in rows)), 18081)
        self.assertEqual(round(sum(float(r["lost"]) for r in rows)), 206337)
        for r in people:
            if r["outcome"] == "log2_IE" and float(r["rate"]) == .5:
                change = round((2**float(r["mean"]) - 1)*100, 1)
                self.assertEqual(change, {"Chicago": 22.4, "UK": 23.9}[r["source"]])
