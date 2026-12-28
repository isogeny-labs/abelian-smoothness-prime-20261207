import hashlib
import math
import random
import unittest

import _native_accel
import cm_cryptographic
import cm_smoothness
from cm_smoothness import (
    CM_CLASSES,
    cornacchia_cm_norm,
    factor_exact,
    is_B_smooth,
    is_prime_exact,
    run,
    sieve,
    smooth_factors,
)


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

    def test_edge_cases_semiprimes_and_prime_powers(self):
        self.assertFalse(is_B_smooth(-12, 10))
        self.assertFalse(is_B_smooth(10, 0))
        self.assertFalse(is_B_smooth(2, 1))
        self.assertEqual(smooth_factors(1, 10), [])
        self.assertEqual(smooth_factors(8, 1), [8])
        self.assertEqual(smooth_factors(1 << 40, 2), [2] * 40)
        self.assertFalse(is_B_smooth((1 << 40) * 3, 2))
        self.assertTrue(is_B_smooth((1 << 40) * 3, 3))

        # Strong pseudoprime to bases (2, 3, 5, 7): 151 * 751 * 28351
        sp = 3_215_031_751
        self.assertFalse(is_prime_exact(sp))
        self.assertEqual(factor_exact(sp), {151: 1, 751: 1, 28351: 1})
        self.assertFalse(is_B_smooth(sp, 28350))
        self.assertTrue(is_B_smooth(sp, 28351))

        # Full 64-bit boundary prime 2^64 - 59 and 64-bit semiprime
        p64_max = (1 << 64) - 59
        self.assertTrue(is_prime_exact(p64_max))
        self.assertFalse(is_prime_exact(p64_max - 2))
        semi64 = 4_294_967_291 * 2_147_483_647
        self.assertFalse(is_B_smooth(semi64, 4_294_967_290))
        self.assertTrue(is_B_smooth(semi64, 4_294_967_291))
        self.assertEqual(
            smooth_factors(semi64, 4_294_967_291),
            [2_147_483_647, 4_294_967_291],
        )

        # >64-bit smoothness fallback path
        big_smooth = (2**40) * (5003**2) * (65537**2)
        self.assertFalse(is_B_smooth(big_smooth, 65536))
        self.assertTrue(is_B_smooth(big_smooth, 65537))
        self.assertEqual(
            smooth_factors(big_smooth, 65537),
            [2] * 40 + [5003, 5003, 65537, 65537],
        )

    def test_cornacchia_cm_norm(self):
        heegner = (3, 4, 7, 8, 11, 19, 43, 67, 163)
        test_primes = [q for q in sieve(600) if q >= 5][:30]
        saved = cm_smoothness.NATIVE
        for d_abs in heegner:
            for p in test_primes:
                if 4 * p <= d_abs:
                    continue
                sol = cornacchia_cm_norm(d_abs, p)
                if saved is not None:
                    try:
                        cm_smoothness.NATIVE = None
                        sol_py = cornacchia_cm_norm(d_abs, p)
                    finally:
                        cm_smoothness.NATIVE = saved
                    self.assertEqual(sol, sol_py, (d_abs, p))
                if sol is not None:
                    t, v = sol
                    if p == d_abs:
                        self.assertEqual((t, v), (0, 2))
                    else:
                        self.assertGreater(t, 0)
                    self.assertGreater(v, 0)
                    self.assertEqual(t * t + d_abs * v * v, 4 * p)

    def test_rust_vs_pure_python_equivalence(self):
        saved = cm_smoothness.NATIVE
        if saved is None:
            self.skipTest("native Rust library unavailable")
        rng = random.Random(0x12345678)
        samples = [
            (rng.randrange(2, 1 << 64), rng.choice([2, 15, 257, 5000, 65536, 2_500_000]))
            for _ in range(300)
        ] + [
            (65537 * 65539 * 65543, 65543),
            (65537 * 65539 * 65543, 65542),
            (5003**3, 5003),
            (5003**3, 5002),
        ]
        try:
            rust_smooth = [is_B_smooth(n, b) for n, b in samples]
            rust_sfac = [smooth_factors(n, b) for n, b in samples[:80]]
            rust_fac = [factor_exact(n) for n, _ in samples[:80]]
            cm_smoothness.NATIVE = None
            py_smooth = [is_B_smooth(n, b) for n, b in samples]
            py_sfac = [smooth_factors(n, b) for n, b in samples[:80]]
            py_fac = [factor_exact(n) for n, _ in samples[:80]]
        finally:
            cm_smoothness.NATIVE = saved
        self.assertEqual(rust_smooth, py_smooth)
        self.assertEqual(rust_sfac, py_sfac)
        self.assertEqual(rust_fac, py_fac)

    def test_frozen_cm_recount_digests_and_exact_counts(self):
        rng = random.Random(0xCAFE)
        f_choices = [1, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
        u_list = [3, 4, 6, 8, 12]
        all_rows = []
        for D in CM_CLASSES:
            for f in f_choices:
                all_rows.extend(run(D.D, f, 60, 1000 // len(f_choices), u_list, rng))
        self.assertEqual(len(all_rows), 765)

        h_cm = hashlib.sha256()
        cm_counts = []
        for u in u_list:
            hits = 0
            for r in all_rows:
                B = max(2, round(r.p ** (1.0 / u)))
                h_cm.update(f"{r.n}\t{B}\n".encode())
                if is_B_smooth(r.n, B):
                    hits += 1
            cm_counts.append(hits)
        self.assertEqual(
            h_cm.hexdigest(),
            "ffebdce81b0a5fec612ca0f8365437f02e9c5e3b4745a642215089dc2c065809",
        )
        self.assertEqual(cm_counts, [21, 1, 0, 0, 0])

        h_ctrl = hashlib.sha256()
        ctrl_rng = random.Random(0xFEEDBEEF)
        ctrl_counts = []
        for u in u_list:
            ns = []
            bs = []
            hits = 0
            for _ in range(10000):
                p = ctrl_rng.randrange(1 << 63, 1 << 64) | 1
                bound = 2 * int(math.isqrt(p))
                t = ctrl_rng.randrange(-bound, bound + 1)
                n = p + 1 - t
                if n <= 4:
                    continue
                B = max(2, round(int(p) ** (1.0 / u)))
                h_ctrl.update(f"{n}\t{B}\n".encode())
                if _native_accel.NATIVE is not None and n <= _native_accel.U64_MAX:
                    ns.append(n)
                    bs.append(B)
                elif is_B_smooth(n, B):
                    hits += 1
            if ns and _native_accel.NATIVE is not None:
                hits += sum(_native_accel.NATIVE.is_b_smooth_batch_u64(ns, bs))
            ctrl_counts.append(hits)
        self.assertEqual(
            h_ctrl.hexdigest(),
            "f07f9621a91e164d28d5942c3957d1fccd203ed5d62f8cf908b24d25cc2cecff",
        )
        self.assertEqual(ctrl_counts, [459, 35, 0, 0, 0])

    def test_cryptographic_cm_helpers(self):
        self.assertEqual(cm_cryptographic.gen_curves_for_D((-7, 5, 256, 0xCAFE)), (-7, []))
        d_val, curves = cm_cryptographic.gen_curves_for_D((-3, 2, 128, 0xCAFE))
        self.assertEqual(d_val, -3)
        self.assertEqual(len(curves), 2)
        for p, t, n in curves:
            self.assertEqual(4 * p, t * t + 3)
            self.assertEqual(n, p + 1 - t)
            self.assertTrue(cm_cryptographic.miller_rabin(p))


if __name__ == "__main__":
    unittest.main()
