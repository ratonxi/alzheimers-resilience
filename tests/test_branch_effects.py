"""Small artificial cases for the two-term simulation. No participant data."""
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import sys
import unittest
from unittest.mock import patch


DIR = Path(__file__).resolve().parents[1] / "studies/branch-effects"


def load(name):
    spec = spec_from_file_location("test_branch_" + name, DIR / (name + ".py"))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


SCORES = load("scores")
with patch.dict(sys.modules, {"scores": SCORES}):
    VERIFY = load("verify")
    CHANGE = load("transitions")


class TwoTerms(unittest.TestCase):
    def test_scoring(self):
        all_quiet = [0]*128
        tied = [1]*128
        self.assertEqual(SCORES.score(all_quiet, 0, 0)[5:8], (8, 0, 0))
        self.assertEqual(SCORES.score(tied, 0, 0)[5:8], (0, 8, 16))
        r = [0]*128
        # The B answer is correct on queries 0, 2, 5 and 7 when grouped by history.
        for history, query in product(range(4), range(2)):
            answer = 32 if 2*history+query in (0, 2, 5, 7) else 96
            r[answer + 16 + 4*history + 2 + query] = 4
        self.assertEqual(SCORES.score(r, 1, 1), (4, 4, 0, 8, 0, 0, 0, 32, 4, 4, 0, 4, 0))
        self.assertEqual(SCORES.score(r, 1, 0)[5], 8)
        self.assertEqual(SCORES.score(r, 0, 1)[5], 8)
        inverted = r[:32] + r[96:] + r[64:96] + r[32:64]
        self.assertEqual(SCORES.score(inverted, 1, 1)[:5], (-4, 0, 4, 0, 8))
        r[32+16+2] = 0
        self.assertEqual(SCORES.score(r, 1, 1)[:6], (3, 3, 0, 7, 0, 1))

    def test_interaction_and_symmetry(self):
        self.assertEqual(VERIFY.effects(0, 0, 0, 2), (2, 2, 2, 0, 2, 0, 2, 0, 2))
        self.assertEqual(VERIFY.effects(1, 4, 2, 5), (6, 2, 0, 3, 3, 1, 1, 2, 4))
        for a,b,c,d in product((-1, 0, 1), repeat=4):
            x = VERIFY.effects(a,b,c,d)
            y = VERIFY.effects(a,c,b,d)
            self.assertEqual(x[:3], (y[1], y[0], y[2]))
            self.assertEqual(x[7], -y[7])
            self.assertEqual(x[0]+x[1], 2*x[-1])

    def test_paired_queries(self):
        pair = CHANGE.classify
        self.assertEqual([pair(a,b,True) for a,b in [(0,0),(2,2),(4,1),(1,4)]],list("STCW"))
        self.assertEqual(pair(4,1,False),"W")
        p = [0]*128
        p[32+2],p[32+3] = 4,3
        p[96+6],p[96+7] = 2,1
        self.assertEqual(list(CHANGE.histories(p,0,1)),["CW","WC","SS","SS"])
        self.assertEqual(list(CHANGE.histories(p,1,1)),["SS"]*4)
        self.assertEqual(CHANGE.margins({("W","C"):5,("C","S"):3,("C","C"):2},"C"),(5,7))

    def test_sign_test(self):
        for v in ([0]*5, [3,0,-1,-1,5], [2,3,7,-4,-1]):
            permutations = [abs(sum(x*y for x,y in zip(v,s))) for s in product((1,-1), repeat=len(v))]
            p = sum(t >= abs(sum(v)) for t in permutations) / len(permutations)
            self.assertEqual(VERIFY.sign_test(v), p)
        self.assertEqual(VERIFY.sign_test([1]*128), 2**-127)
        self.assertEqual(VERIFY.holm(dict(x=.20, y=.01, z=.18)), dict(y=.03, z=.36, x=.36))
