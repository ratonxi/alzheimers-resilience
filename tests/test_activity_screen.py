"""Small offline examples from the full culture screen."""
import importlib.util
from pathlib import Path
import unittest

PATH = Path(__file__).resolve().parents[1] / "studies/activity-screen/screen.py"
SPEC = importlib.util.spec_from_file_location("rna_screen", PATH)
SCREEN = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SCREEN)


class CultureScreen(unittest.TestCase):
    def test_examples(self):
        names = ["atp8b1", "vgf", "SCG2", "NRN1"]
        data = {(r["gene"], r["population"]): r for r in SCREEN.select(names, ["glut", "gaba"], ["0_6"], True)}
        self.assertEqual(len(data), 8)
        bad = data["ATP8B1", "glut"]
        self.assertEqual((bad["down"], bad["pools"], bad["same_sign"]), ("19", "19", "False"))
        self.assertEqual(float(bad["p_three"]), 1.)
        for (gene, _), row in data.items():
            shared = float(row["q_three_screen"]) < .05
            self.assertEqual(shared, gene in ("VGF", "SCG2"))
            if shared:
                self.assertEqual(row["up"], row["pools"])

    def test_unsupported_comparison(self):
        self.assertEqual(list(SCREEN.select(["VGF"], ["glut"], ["1_6"], True)), [])
        self.assertEqual(list(SCREEN.select(["VGF"], ["nefm_detected"], ["0_1"], True)), [])

    def test_preserve_negative_results(self):
        results = list(SCREEN.select(["Atp8b1"], ["glut"], ["0_6"]))
        self.assertEqual(len(results), 1)
        self.assertAlmostEqual(float(results[0]["change"]), -1.039978018593)
