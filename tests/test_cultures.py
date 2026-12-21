import unittest

from cultures import contrasts, two_sided_t4


class CultureTests(unittest.TestCase):
    def test_exact_sign_inversion(self):
        self.assertEqual(contrasts([1, 1, 1, 1]), (1.0, 0.125))
        self.assertEqual(contrasts([1, -1, 1, -1]), (0.0, 1.0))
        self.assertEqual(contrasts([3, 5]), (4.0, 0.5))

    def test_five_paired_t_reference(self):
        # t=2.828427..., df=4. Two-sided Student t integral.
        self.assertAlmostEqual(two_sided_t4([0, 1, 2, 3, 4]), 0.04742065558431962)
        self.assertEqual(two_sided_t4([0, 0, 0, 0, 0]), 1)
        self.assertEqual(two_sided_t4([-2, -1, 0, 1, 2]), 1)
        with self.assertRaises(ValueError):
            two_sided_t4([1, 2, 3])


if __name__ == "__main__":
    unittest.main()
