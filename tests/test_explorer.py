"""Fast checks of the offline explorer's binary layout and display limits."""
import importlib.util
from pathlib import Path
import unittest


PATH = Path(__file__).resolve().parents[1] / "explorer/build.py"
SPEC = importlib.util.spec_from_file_location("explorer_build", PATH)
BUILD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BUILD)


class Explorer(unittest.TestCase):
    def setUp(self):
        self.row = dict(gene="Example", pools="19", up="0", down="19", quartile="3",
                        baseline="1", change="-1.2", se="0.11", p="0.00001",
                        q_local="0.00004", q_screen="0.0001")
        self.extra = dict(self.row, same_sign="False", lines_agree="True",
                          baseline_supported="True", change_B="0.2", change_F="0.4",
                          p_three="1", q_three="1", q_three_screen="1")

    def test_packed_records(self):
        self.assertEqual((BUILD.ROW.size, BUILD.MAIN.size, BUILD.TRIPLE.size), (45, 42, 36))
        short = BUILD.record(2, self.row, None)
        full = BUILD.record(2, self.row, self.extra)
        self.assertEqual(len(short), 42)
        self.assertEqual(len(full), 78)
        self.assertEqual(short[0], 2)
        self.assertEqual(full[0], 128 + short[0])
        self.assertEqual(short[1:], full[1:42])
        flags, index, _, _, p, q, global_q = BUILD.TRIPLE.unpack(full[42:])
        self.assertEqual((flags, index, p, q, global_q), (6, 2, 1, 1, 1))

    def test_invalid_input(self):
        for other in ({"gene": "Other"}, {"q_three": "1.5"}, {"same_sign": "unknown"}):
            with self.assertRaises(ValueError):
                BUILD.record(2, self.row, dict(self.extra, **other))
        for bad in ({"up": "1"}, {"gene": "<tag>"}, {"se": "-1"}, {"p": "nan"}):
            with self.assertRaises(ValueError):
                BUILD.record(2, dict(self.row, **bad), None)

    def test_pointwise_limits(self):
        self.assertAlmostEqual(BUILD.t_limit(18), 2.10092204, places=7)
        self.assertAlmostEqual(BUILD.t_limit(19), 2.09302405, places=7)
