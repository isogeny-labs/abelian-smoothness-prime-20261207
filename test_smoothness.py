import unittest

from cm_smoothness import is_B_smooth, smooth_factors


class SmoothnessTest(unittest.TestCase):
    def test_cutoff_and_multiplicity(self):
        self.assertTrue(is_B_smooth(1, 1))
        self.assertFalse(is_B_smooth(0, 100))
        self.assertTrue(is_B_smooth(12, 12))
        self.assertFalse(is_B_smooth(5003 * 5009, 5003))
        self.assertTrue(is_B_smooth(5003 * 5009, 5009))
        self.assertEqual(smooth_factors(3 * 5003**2, 5003), [3, 5003, 5003])
        self.assertEqual(smooth_factors(2 * 5003, 5000), [10006])

    def test_against_product_closure(self):
        for bound in range(1, 25):
            attainable = {1}
            for n in range(2, 501):
                if any(
                    n % d == 0 and n // d in attainable for d in range(2, bound + 1)
                ):
                    attainable.add(n)
                self.assertEqual(is_B_smooth(n, bound), n in attainable, (n, bound))
