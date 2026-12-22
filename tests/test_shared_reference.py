"""Small independent examples of coupling through a common reference."""
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from pathlib import Path
import shutil
from statistics import mean, variance
import tempfile
import unittest


DIR = Path(__file__).resolve().parents[1] / "studies/shared-reference"
spec = spec_from_file_location("mouse_reference_audit", DIR / "audit.py")
CHECK = module_from_spec(spec)
spec.loader.exec_module(CHECK)


class SharedReference(unittest.TestCase):
    def test_ten_splits(self):
        d = [1, 2, 3, 4, 5]
        v = [0] + d + [0]
        g = {(i,j): x*y for i,x in enumerate(v) for j,y in enumerate(v) if i <= j}
        common, corrected = CHECK.basic(g, [0], range(1,6), [6])
        observed = []
        for pair in combinations(range(5), 2):
            first = mean(d[i] for i in pair)
            second = mean(d[i] for i in range(5) if i not in pair)
            observed.append(first*second)
        self.assertEqual(len(observed),10)
        self.assertEqual(common,9)
        self.assertEqual(corrected,8.5)
        self.assertEqual(corrected,mean(observed))
        self.assertEqual(common-corrected,variance(d)/5)

    def test_permutation_ties(self):
        self.assertEqual(CHECK.probability([1]*252), (252,252,1.))
        self.assertEqual(CHECK.probability([1,1,2,3,4]), (2,5,.8))
        self.assertEqual(CHECK.probability([3,1,2,3,4]), (4,3,1.))

    def test_published_tables(self):
        tests = CHECK.audit()
        for sex in CHECK.SEXES:
            self.assertAlmostEqual(float(tests[sex,"corrected"]["holm2"]), 152/252)

    def test_refit_requires_a_match(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "copy"
            shutil.copytree(CHECK.DATA, p)
            self.assertEqual(len(CHECK.compare_refit(p)),7)
            (p / "reference_products.tsv").unlink()
            self.assertEqual(len(CHECK.compare_refit(p)),6)
            f = p / "reference_tests.tsv"
            original = f.read_text(encoding="utf-8")
            f.write_text(original.replace("3348","3347",1), encoding="utf-8")
            with self.assertRaises(ValueError):
                CHECK.compare_refit(p)
            f.write_text(original.rsplit("\n",2)[0] + "\n",encoding="utf-8")
            with self.assertRaises(ValueError):
                CHECK.compare_refit(p)
