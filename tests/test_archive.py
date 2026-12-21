"""Checks for the research archive reader."""
from pathlib import Path
import tempfile
import unittest

from verify_archive import check_links, safe_path, verify


class ArchiveTests(unittest.TestCase):
    def test_inventory(self):
        counts, size, topics, links = verify()
        self.assertEqual(counts, {"notes": 638, "code": 1196, "tables": 122})
        self.assertEqual(size, 28876630)
        self.assertEqual(topics, 28)
        self.assertGreater(links, 2500)

    def test_unexpected_path(self):
        for bad in ["../code/k/x.py", "/root/path/a.py", "tables/t/x.py",
                    "code/k/../../keys.py", "code/test/x.zip", "code/./a.py"]:
            with self.subTest(path=bad), self.assertRaises(ValueError):
                safe_path(Path("."), bad, "code")

    def test_missing_link(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d).resolve()
            page = root / "README.md"
            page.write_text("[Missing](missing.md)", encoding="utf-8")
            with self.assertRaises(ValueError):
                check_links(root, page)


if __name__ == "__main__":
    unittest.main()
