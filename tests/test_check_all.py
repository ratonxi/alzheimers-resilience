"""Test the offline suite on small, intentionally altered files and mock results."""
from contextlib import redirect_stdout
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import check_all as suite


@unittest.skipUnless(sys.version_info >= (3, 11), "The complete suite requires Python 3.11+")
class TestSuite(unittest.TestCase):
    def test_inventory(self):
        for command in suite.COMMANDS.values():
            if command[0] != "-m":
                self.assertTrue((suite.ROOT / command[0]).is_file())
                self.assertFalse(command[0].startswith("archive/"))
            self.assertNotIn("--download", command)
        registered = {p.parent.name for p in (suite.ROOT / "studies").glob("*/SHA256SUMS")}
        self.assertEqual(registered, set(suite.MANIFESTS))

    def test_manifest(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            table = root / "aggregates" / "example.tsv"
            table.parent.mkdir()
            table.write_bytes(b"abc")
            digest = hashlib.sha256(b"abc").hexdigest()
            entry = digest + "  aggregates/example.tsv\n"
            manifest = root / "SHA256SUMS"
            manifest.write_text(entry, encoding="utf-8")
            self.assertEqual(suite.check_manifest(root), (1, 1))
            table.write_bytes(b"def")
            with self.assertRaises(ValueError):
                suite.check_manifest(root)
            table.write_bytes(b"abc")
            for invalid in [entry * 2, digest + "  ../outside.tsv\n", ""]:
                manifest.write_text(invalid, encoding="utf-8")
                with self.assertRaises(ValueError):
                    suite.check_manifest(root)
            manifest.write_text(entry, encoding="utf-8")
            (table.parent / "extra.tsv").write_bytes(b"abc")
            with self.assertRaises(ValueError):
                suite.check_manifest(root)

    def test_exit_and_json(self):
        out = io.StringIO()
        with patch.object(suite, "run", side_effect=[(False, "trace"), (True, "logs")]) as run:
            with redirect_stdout(out):
                status = suite.main(["--only", "core", "mouse", "core", "--json"])
            self.assertEqual(run.call_count, 2)
        self.assertEqual(status, 1)
        self.assertEqual(json.loads(out.getvalue()), {"core": False, "mouse": True})
        with patch.object(suite, "run") as run:
            with redirect_stdout(io.StringIO()):
                self.assertEqual(suite.main(["--list"]), 0)
            run.assert_not_called()
