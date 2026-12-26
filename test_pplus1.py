import json
import math
import unittest

from pplus1_certificates import CERTIFICATES, EXPECTED_LOG_WORK
from pplus1_ph import FACTORS218, P218, recover_planted_secret
from pplus1_scan import (
    NAMED_FIELDS,
    algebraic_form,
    cm_trace_zero_model,
    flint,
    kronecker,
    ph_summary,
    probable_prime,
)


class PPlus1ScannerTest(unittest.TestCase):
    def test_algebraic_components_multiply_to_group_order(self):
        cases = list(CERTIFICATES) + [(255, 19), (251, 9), (414, 17)]
        for n, c in cases:
            with self.subTest(n=n, c=c):
                detected = algebraic_form(n, c)
                self.assertIsNotNone(detected)
                _, components = detected
                product = 1
                for component in components:
                    product *= component
                self.assertEqual(product, 2**n - c + 1)

    def test_exact_factorization_certificates(self):
        for (n, c), factors in CERTIFICATES.items():
            with self.subTest(n=n, c=c):
                product = 1
                for q, exponent in factors.items():
                    product *= q**exponent
                    if flint is not None:
                        self.assertTrue(flint.fmpz(q).is_prime())
                    else:
                        self.assertTrue(probable_prime(q), q)
                self.assertEqual(product, 2**n - c + 1)
                _, _, log_work = ph_summary(list(factors.items()))
                self.assertAlmostEqual(log_work, EXPECTED_LOG_WORK[n, c], places=3)

    def test_deferred_factorization_certificates(self):
        with open("pplus1_deferred_certificates.json") as handle:
            certificates = json.load(handle)
        self.assertEqual(len(certificates), 22)
        for key, certificate in certificates.items():
            with self.subTest(case=key):
                product = 1
                for q, exponent in certificate["factors"]:
                    product *= q**exponent
                    if flint is not None:
                        self.assertTrue(flint.fmpz(q).is_prime())
                    else:
                        self.assertTrue(probable_prime(q), q)
                n, c = certificate["n"], certificate["c"]
                self.assertEqual(product, 2**n - c + 1)

    def test_expanded_cm_screen(self):
        for _, p in NAMED_FIELDS:
            self.assertIsNotNone(cm_trace_zero_model(p))
        self.assertEqual(cm_trace_zero_model(2**224 - 2**96 + 1)[:2], (-11, -32768))
        self.assertEqual(cm_trace_zero_model(2**255 - 19)[:2], (-8, 8000))
        self.assertEqual(cm_trace_zero_model(2**218 - 257)[:2], (-4, 1728))
        self.assertEqual(kronecker(-11, 2**224 - 2**96 + 1), -1)

    def test_mersenne_multiplicity_cost(self):
        _, work, log_work = ph_summary([(2, 521)])
        self.assertAlmostEqual(work, 521 * math.sqrt(2))
        self.assertAlmostEqual(log_work, 9.525139562278508)

    def test_complete_218_bit_pohlig_hellman(self):
        self.assertEqual(FACTORS218, CERTIFICATES[218, 257])
        generator, recovered, baby_slots = recover_planted_secret()
        self.assertEqual(generator[0], 5)
        self.assertEqual(recovered, 123456789012345678901234567890)
        self.assertEqual(baby_slots, 3824)
        self.assertEqual(P218.bit_length(), 218)


if __name__ == "__main__":
    unittest.main()
