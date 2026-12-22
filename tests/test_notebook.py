"""Only the reviewed, unexecuted public tutorial belongs in this project."""
import ast
import json
from pathlib import Path
import unittest


PROJECT = Path(__file__).resolve().parents[1]
NOTEBOOK = PROJECT / "notebooks/first-checks.ipynb"


class Notebook(unittest.TestCase):
    def test_clean_source(self):
        nb = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
        self.assertEqual(nb["nbformat"], 4)
        self.assertEqual(set(nb["metadata"]), {"kernelspec", "language_info"})
        ids = set()
        programs = []
        for cell in nb["cells"]:
            self.assertIn(cell["cell_type"], ("markdown", "code"))
            self.assertNotIn(cell["id"], ids)
            ids.add(cell["id"])
            self.assertIsNone(cell.get("execution_count"))
            self.assertFalse(cell.get("outputs"))
            self.assertFalse(cell.get("attachments"))
            self.assertEqual(cell["metadata"], {"id": cell["id"]})
            if cell["cell_type"] == "code":
                program = "".join(cell["source"])
                ast.parse(program)
                programs.append(program)
        self.assertEqual(len(programs), 8)
        self.assertIn('expected_commit = "d4e5a63fdbf3c101de59c0a76a6d68bc6ded87e4"', programs[0])
        self.assertIn('repo_url = "https://github.com/ratonxi/alzheimers-resilience.git"', programs[0])
        self.assertIn("Alzheimer’s Resilience Project", "".join(nb["cells"][0]["source"]))
        self.assertIn("actual_commit != expected_commit", programs[0])
        self.assertIn("fetched != expected_commit", programs[0])
        self.assertIn('"fetch", "--quiet", "--depth", "1"', programs[0])
        self.assertIn("check_all.py", programs[-1])
        self.assertIn("r89_transitions.tsv", programs[6])
        self.assertIn("agreement_tests.tsv", programs[5])
        self.assertIn("recovery_changes.tsv", programs[4])
