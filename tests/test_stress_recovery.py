"""Artificial profiles and readout identities for the single-line stress dataset."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import unittest


BASE = Path(__file__).resolve().parents[1] / "studies/stress-recovery"


def load(name):
    spec = spec_from_file_location("stress_check_"+name, BASE/(name+".py"))
    mod = module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


M = load("measurements")
S = load("source")
A = load("audit")


class StressTest(unittest.TestCase):
    def test_return_and_overshoot(self):
        ref = [3]*3
        self.assertEqual(M.summary(ref,[4]*3,[3]*3)["closer_count"],27)
        self.assertEqual(M.summary(ref,[3]*3,[3]*3)["closer_count"],0)
        self.assertEqual(M.summary(ref,[4]*3,[2]*3)["closer_count"],0)
        result = M.summary(ref,[5]*3,[2]*3)
        self.assertEqual((result["closer_count"],result["crossed_count"]),(27,27))
        self.assertEqual(M.summary(ref,[2]*3,[0]*3)["early"],-1)
        with self.assertRaises(ValueError):
            M.summary(ref,[3],ref)

    def test_target_ratio(self):
        up,down = ([f"x{i}" for i in range(80)], [f"y{i}" for i in range(80)])
        base = dict.fromkeys(up+down,0)
        counts = dict(base, VGF=10, SCG2=5)
        result = M.measurements(counts,1000000,(up,down))
        self.assertEqual(result["score"],0)
        self.assertEqual(result["ratio"],1)
        self.assertLess(result["ratio_half"],1)
        counts["SCG2"] = 0
        with self.assertRaises(ValueError):
            M.measurements(counts,1000000,(up,down))
        self.assertNotIn("ratio",M.measurements(counts,1000000,(up,down),False))
        with self.assertRaises(ValueError):
            M.measurements(counts,1000000,(up[:-1],down),False)

    def test_versions(self):
        self.assertEqual(S.stable("ENSG00000145362.21"),"ENSG00000145362")
        self.assertEqual(S.stable("ID.02_PAR_Y"),"ID.02_PAR_Y")

    def test_published_profiles(self):
        rows = A.audit()
        self.assertEqual(len(rows),20)
        for model in A.MODELS:
            for name in ("score","ratio"):
                self.assertEqual(int(rows[model,name]["omissions"]),27)
