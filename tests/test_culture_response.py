"""Fast checks on the two paired-culture studies. No external files or dependencies."""
import importlib.util
import itertools
from pathlib import Path
import unittest

STUDIES = Path(__file__).resolve().parents[1] / "studies"


def load(study):
    spec = importlib.util.spec_from_file_location(study, STUDIES / study / "audit.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


pools = load("culture-response")
regulators = load("regulator-response")


class PairedCultures(unittest.TestCase):
    def test_paired_statistics(self):
        for v in [(1, 0, -1), (2, 0, 0, 2), (1, 5, 2, 7, 9), (0.25, -0.5, 0.75, 0.25)]:
            p = sum(abs(sum(sign * x for sign, x in zip(s, v))) >= abs(sum(v))
                    for s in itertools.product((-1, 1), repeat=len(v))) / 2**len(v)
            self.assertEqual(pools.sign_flip(v), p)
        self.assertEqual(pools.sign_flip([1]*20), 2**-19)
        self.assertEqual(pools.sign_flip([1]*5), 1/16)
        self.assertEqual(pools.holm([0.04, 0.01, 0.02]), [0.04, 0.03, 0.04])

    def test_all_pools(self):
        pools.verify_files()
        data = pools.collect()
        rows = pools.verify(pools.read("contrasts"), data)
        self.assertEqual(len(rows), 18)
        for pop, n, positives in [("GABA", 20, 20), ("Glut", 19, 18)]:
            delta = pools.differences(data, pop, 0, 6, "ratio")
            self.assertEqual(len(delta), n)
            self.assertEqual(sum(v > 0 for v in delta.values()), positives)
            self.assertEqual(pools.sign_flip(pools.batch_means(delta, data[0]).values()), 0.0625)
            adjusted = pools.differences(data, pop, 0, 6, "ratio", "markers")
            self.assertEqual(sum(x > 0 for x in adjusted.values()), 18)

    def test_repeated_archive_fails(self):
        sources = pools.read("sources")
        sources[0]["tar_sha256"] = sources[-1]["tar_sha256"]
        with self.assertRaisesRegex(ValueError, "Duplicated"):
            pools.source_design(sources)

    def test_change_in_denominator(self):
        predictions, cells, changes = regulators.validate()
        self.assertEqual(sum(int(r["concordant"]) for r in predictions), 6)
        self.assertTrue(all(float(r["mean"]) > 0 for r in predictions))
        x = {int(r["hour"]): r for r in cells if r["population"] == "GABA" and r["background"] == "WT"}
        self.assertLess(int(x[6]["annotated"]), int(x[0]["annotated"]))
        self.assertGreater(int(x[6]["marked"]), int(x[0]["marked"]))
        self.assertGreater(min(float(r["agreement"]) for r in x.values()), 0.99)
        self.assertLess(float(x[0]["retained"]), 0.5)
        self.assertGreater(float(x[6]["retained"]), 0.7)

        def hits(view):
            return {(r["background"], r["population"], r["early"], r["late"], r["pattern"])
                    for r in changes if r["view"] == view and r["pattern"].endswith("_only")}

        self.assertEqual(len(hits("authors")), 3)
        self.assertEqual(len(hits("markers")), 1)
        self.assertFalse(hits("authors") & hits("markers"))


if __name__ == "__main__":
    unittest.main()
