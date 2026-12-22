"""Small offline checks for the association lookup. Use --audit for the entire screen."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import unittest


PATH = Path(__file__).resolve().parents[1] / "studies/atlas-replication/lookup.py"
SPEC = spec_from_file_location("atlas_lookup", PATH)
lookup = module_from_spec(SPEC)
SPEC.loader.exec_module(lookup)


class TestAtlas(unittest.TestCase):
    def test_bh(self):
        for a,b in zip(lookup.bh([1, 0.04, 0.01, 0.04]), [1, 0.16/3, 0.04, 0.16/3]):
            self.assertAlmostEqual(a,b)
        with self.assertRaises(ValueError):
            lookup.bh([0.01, 1.02])

    def test_lookup(self):
        self.assertEqual(len(list(lookup.all_tables())), 20)
        data = lookup.inspect(["VGF", "CCNT2-AS1"], stage="late", group="vip")
        self.assertEqual(len(data), 4)
        for row in data:
            self.assertEqual(float(row["estimate"]) > 0, row["gene"] == "CCNT2-AS1")
            if row["gene"] == "VGF":
                self.assertEqual(float(row["q_local"]) < .05, row["atlas"] == "chicago")

    def test_files(self):
        for _, _, _, path in lookup.all_tables():
            self.assertTrue(path.is_file())
