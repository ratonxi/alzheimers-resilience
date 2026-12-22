"""Offline checks for the UK primary family, support and selection accounting."""
import csv
import math
from pathlib import Path
import unittest


BASE = Path(__file__).resolve().parents[1] / "studies/uk-temporal/aggregates"


def rows(table):
    with (BASE / ("r90_uk_" + table + ".tsv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class TestTemporal(unittest.TestCase):
    def test_primary(self):
        main = [d for d in rows("results") if d["check"] == "base"]
        self.assertEqual(len(main), 6)
        self.assertEqual(len({(d["group"], d["outcome"]) for d in main}), 6)
        self.assertEqual(sum(r["status"] == "ok" for r in main), 5)
        bound = 0
        for i, d in enumerate(sorted(main, key=lambda a: float(a["p"]) if a["status"] == "ok" else 1)):
            self.assertEqual(int(d["AD"]) + int(d["CNTRL"]), int(d["people"]))
            ok = 2 * int(d["detected"]) >= int(d["people"])
            self.assertEqual(ok, d["status"] == "ok")
            bound = min(1.0, max(bound, (6-i) * (float(d["p"]) if ok else 1)))
            self.assertAlmostEqual(bound, float(d["holm6"]), places=8)
            self.assertGreater(bound, 0.05)
            self.assertGreater(float(d["loo_low"]) * float(d["loo_high"]), 0)
            self.assertGreater(float(d["estimate"]) * int(d["sign"]), 0)
            self.assertEqual(float(d["confirmed"]), 0)

    def test_selection(self):
        cov = rows("coverage")
        primary = [r for r in cov if r["alternate"] == "0"]
        self.assertEqual(sum(int(r["people"]) for r in primary), 53)
        self.assertEqual(sum(int(r["neuronal_nuclei"]) for r in primary), 67609)
        self.assertEqual(sum(int(r["vip_nuclei"]) for r in primary), 4983)
        self.assertEqual({r["diagnosis"]: int(r["min10"]) for r in primary}, {"AD": 28, "CNTRL": 16})
        for row in cov:
            n = [int(row[k]) for k in ("people", "min1", "min5", "min10", "min20", "min50")]
            self.assertEqual(n, sorted(n, reverse=True))
        base = next(r for r in rows("results") if r["check"] == "base" and r["outcome"] == "VGF")
        repeat = next(r for r in rows("selection") if r["alternate"] == "0" and
                      r["target"] == "VGF" and r["test"] == "min10" and r["adjustment"] == "vip")
        for key in ("estimate", "p", "low", "high", "se", "people"):
            self.assertTrue(math.isclose(float(base[key]), float(repeat[key]), abs_tol=1e-8))
