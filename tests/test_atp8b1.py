"""Aggregate tests for the two neighbouring ATP8B1 peaks."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import tempfile
import unittest


PATH = Path(__file__).resolve().parents[1] / "studies/atp8b1/audit.py"
SPEC = spec_from_file_location("atp8b1_audit", PATH)
AUDIT = module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)


class JointPeaks(unittest.TestCase):
    def test_primary_results_and_contrasts(self):
        main, subtypes = AUDIT.check()
        self.assertEqual(len(main), 6)
        for row in main:
            if row["term"] == "A_minus_B":
                self.assertEqual(float(row["holm6"]) < .05, row["study"] == "PFC")
            else:
                self.assertGreater(float(row["lo"]), 0)
                self.assertLess(float(row["holm6"]), .05)
        for row in subtypes:
            self.assertLess(float(row["holm3"]), .05)
        rows = [r for r in AUDIT.read("r84_joint18_sensitivities")
                if r["subset"] == "all" and r["term"] == "r_A_minus_B"
                and r["gene"] == "ATP8B1" and r["mode"] == "base"]
        self.assertEqual(len(rows), 2)
        for r in rows:
            self.assertGreater(float(r["p"]), .05)

    def test_reject_changed_nucleus_count(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "r84_joint18_main.tsv"
            original = (AUDIT.HERE / "aggregates" / path.name).read_text(encoding="utf8")
            self.assertIn("86613", original)
            path.write_text(original.replace("86613", "86612", 1), encoding="utf8")
            with self.assertRaisesRegex(ValueError, "nuclei"):
                AUDIT.compare_refit(path.parent)
