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
        self.assertEqual(len(programs), 5)
        self.assertIn('expected_commit = "b91a3e295d3c3e90a5cb9b1ab55a62ba1fd9e1f2"', programs[0])
        self.assertIn("actual_commit != expected_commit", programs[0])
        self.assertIn('"--branch", "v0.3.0"', programs[0])
