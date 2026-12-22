"""Sanity checks on tests of selection and synthetic outcome reconstruction."""
import importlib.util
from pathlib import Path
import unittest

STUDIES = Path(__file__).resolve().parents[1] / "studies"


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, STUDIES / name / file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Selection(unittest.TestCase):
    def test_numeric(self):
        check = load("marker-selection", "audit.py")
        self.assertAlmostEqual(check.student(1., 1), .5, places=11)
        self.assertAlmostEqual(check.student(-2.2281388519649385, 10), .05, places=8)
        self.assertAlmostEqual(check.student(0., 108), 1., places=10)
        self.assertEqual(check.holm([.25, .125, 1, .125]), [.5, .5, 1., .5])

    def test_denominators(self):
        check = load("marker-selection", "audit.py")
        main, total, coverage = check.check()
        self.assertEqual((len(main), total, coverage), (10, 220, 84))
        selected = [(r["source"], r["measure"], r["positive"], r["people"]) for r in main if float(r["holm10"]) < .05]
        self.assertEqual(selected, [("Chicago", "score_E", "97", "109")])

    def test_memory_tradeoff(self):
        m = load("memory-tradeoff", "verify.py")
        m.manifest()
        raw = m.read()
        self.assertEqual(m.portability(raw), (659, 660, 1792, 125))
        reference, values = m.verify(raw)
        self.assertEqual(len(reference), 216)
        self.assertEqual(len(values), 216)
