"""Small synthetic examples for the two- and three-option response decoder."""
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path
import sys
import unittest
from unittest.mock import patch


DIR = Path(__file__).resolve().parents[1] / "studies/simulation-controls"


def load(label):
    spec = spec_from_file_location("test_control_" + label, DIR / (label + ".py"))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


COUNTS = load("decode")
with patch.dict(sys.modules, {"decode": COUNTS}):
    CONTROL = load("verify")


class SimulationControls(unittest.TestCase):
    def test_silence_tie_and_competition(self):
        v = [0]*128
        self.assertEqual(COUNTS.decode(v, 0, 0, 3)[:4], (0,0,0,8))
        v[32], v[64] = 3, 5
        self.assertEqual(COUNTS.decode(v, 0, 0, 2)[:4], (1,0,0,7))
        self.assertEqual(COUNTS.decode(v, 0, 0, 3)[:4], (0,1,0,7))
        self.assertEqual(COUNTS.decode(v, 0, 0, 3)[7:9], (0,1))
        v[96] = 5
        self.assertEqual(COUNTS.decode(v, 0, 0, 3)[:4], (0,0,1,7))
        self.assertEqual(COUNTS.decode(v, 0, 0, 3)[-1], 1)

    def test_attribution(self):
        # A pure four-way interaction splits its value equally.
        self.assertEqual(CONTROL.shapley([0]*15+[1]), [6]*4)
        self.assertEqual(CONTROL.shapley([i & 1 for i in range(16)]), [24,0,0,0])
        self.assertEqual(CONTROL.shapley([i.bit_count() for i in range(16)]), [24]*4)

    def test_probability(self):
        for v in [(1,1,-1,0,3), (0,0,0), (1,2,-4,-1)]:
            hit = sum(abs(sum(x*y for x,y in zip(v,s))) >= abs(sum(v)) for s in product((-1,1), repeat=len(v)))
            self.assertEqual(CONTROL.sign_probability(v), hit/2**len(v))
