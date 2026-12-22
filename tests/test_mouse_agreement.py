"""Tiny profiles for the opposite-sex projection and conjunction rule."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import unittest


BASE = Path(__file__).resolve().parents[1] / "studies/mouse-agreement"
spec = spec_from_file_location("agreement_checks",BASE / "audit.py")
CHECK = module_from_spec(spec)
spec.loader.exec_module(CHECK)


class MouseAgreement(unittest.TestCase):
    def test_outer_product(self):
        # One feature, 5xFAD column means 2 -> 4 and 7 -> 10.
        female = [0]*5 + [2]*5 + [0]*5 + [4]*5
        male = [0]*5 + [7]*5 + [0]*5 + [10]*5
        g = {(i,j):x*y for i,x in enumerate(female) for j,y in enumerate(male)}
        for sex,expected in [("female", [6]*5+[12]*5), ("male", [14]*5+[20]*5)]:
            v = CHECK.project(g,(5,15),sex)
            self.assertEqual(v,expected)
            null = [CHECK.difference(v,p) for p in CHECK.ALLOCATION]
            self.assertEqual((null[0],null[-1]),(6,-6))
            self.assertEqual(sum(abs(x) >= 6 for x in null),2)
            for i in range(10):
                self.assertEqual(CHECK.difference(v,range(5),i),6)

    def test_omission_and_adjustment(self):
        v = [0]*9+[5]
        self.assertEqual(CHECK.difference(v,range(5)),1)
        self.assertEqual(CHECK.difference(v,range(5),5),1.25)
        self.assertEqual(CHECK.difference(v,range(5),9),0)
        self.assertEqual(CHECK.holm({"x":.01,"y":.01,"z":.2,"w":.9}),
                         {"x":.04,"y":.04,"z":.4,"w":.9})

    def test_ledger(self):
        fits = CHECK.audit()
        self.assertEqual(len(fits),8)
        for t in fits.values():
            self.assertAlmostEqual(float(t["p_both"]),max(float(t["p_female"]),float(t["p_male"])))
            self.assertGreaterEqual(float(t["holm4"]),float(t["p_both"]))
