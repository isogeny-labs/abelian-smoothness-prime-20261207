"""
cm_cryptographic.py — cryptographic-sized CM smoothness measure.

Same regime as cm_smoothness.py but with 256-bit primes (deployed-curve
scale) and a single conductor f=1 per Heegner discriminant so the per-cell
cost stays in reach.

For each Heegner discriminant D in {-3, -4, -7, -8, -11, -19, -43, -67,
-163}, search 256-bit (t, p) with p = (t^2 + |D|) / 4 prime, recording
#E(F_p) = p + 1 - t and its B-smoothness probability at u in {4, 6, 8}.
The expected probability is rho(u) by the Dickman heuristic; we look for
any D whose empirical rate systematically exceeds rho(u).
"""

from __future__ import annotations

import math
import multiprocessing as mp
import os
import random
import sys
import time
from collections import defaultdict
from dataclasses import dataclass

from _native_accel import BIG_MAX, NATIVE, U64_MAX


_CRYPTO_SMALL_ODD = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
    59, 61, 67, 71, 73, 79, 83, 89, 97, 101,
)
_CRYPTO_SMALL_SET = frozenset((2,) + _CRYPTO_SMALL_ODD)
_CRYPTO_ODD_PRIMORIAL_101 = math.prod(_CRYPTO_SMALL_ODD)
_SINCLAIR_U64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def miller_rabin(n: int, witnesses: int = 8, seed: int = 0xCAFE) -> bool:
    """Deterministic for n < 3.3e24 and prob-error ~ 4^(-witnesses) for larger."""
    if n < 2:
        return False
    if not (n & 1):
        return n == 2
    if n <= 101:
        return n in _CRYPTO_SMALL_SET
    if NATIVE is not None:
        if n <= U64_MAX and witnesses >= 7:
            return NATIVE.is_prime_u64(n)
        if n <= BIG_MAX and seed == 0xCAFE and witnesses <= 16:
            return NATIVE.miller_rabin_big(n, max(witnesses, 12))
    if math.gcd(n, _CRYPTO_ODD_PRIMORIAL_101) != 1:
        return False
    if n < 103 * 103:
        return True
    nm1 = n - 1
    s = (nm1 & -nm1).bit_length() - 1
    d = nm1 >> s
    if n < (1 << 64) and witnesses >= 7:
        for a in _SINCLAIR_U64:
            if a >= n:
                a %= n
                if a == 0:
                    continue
            x = pow(a, d, n)
            if x == 1 or x == nm1:
                continue
            for _ in range(s - 1):
                x = (x * x) % n
                if x == nm1:
                    break
            else:
                return False
        return True
    # Fast base-2 screen rejects >99.999% of composites before seeding Mersenne Twister
    x2 = pow(2, d, n)
    if x2 != 1 and x2 != nm1:
        for _ in range(s - 1):
            x2 = (x2 * x2) % n
            if x2 == nm1:
                break
        else:
            return False
    rng = random.Random(seed ^ n)
    for _ in range(witnesses):
        a = rng.randrange(2, nm1)
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho_ref(u: float) -> float:
    if u <= 1.0:
        return 1.0
    if u <= 2.0:
        return 0.306853
    if u <= 3.0:
        return 0.0486
    if u <= 4.0:
        return 0.00491
    if u <= 5.0:
        return 0.000355
    if u <= 6.0:
        return 1.86e-5
    if u <= 8.0:
        return 2.77e-8
    if u <= 12.0:
        return 4.27e-15
    return 1e-30


def is_B_smooth(n: int, B: int) -> bool:
    """Legacy capped classifier, retained for provenance only.

    It cannot certify B-smoothness for 256-bit n with B ~ 2^64: a composite
    remainder with several factors above the small-prime cutoff is classified
    non-smooth. Do not cite its 0/1208 output as smoothness evidence; see
    ALGORITHM.md.
    """
    if n <= 1:
        return False
    if n <= B:
        return miller_rabin(n) or n == 1
    if B < 2:
        return False
    rem = n
    if not (rem & 1):
        rem >>= (rem & -rem).bit_length() - 1
        if rem == 1:
            return True
    if B >= 101:
        g = math.gcd(rem, _CRYPTO_ODD_PRIMORIAL_101)
        while g > 1:
            rem //= g
            if rem == 1:
                return True
            g = math.gcd(rem, g)
    else:
        for q in _CRYPTO_SMALL_ODD:
            if q > B:
                return False
            while rem % q == 0:
                rem //= q
            if rem == 1:
                return True
    if rem <= B and miller_rabin(rem):
        return True
    return False


@dataclass
class Histogram:
    u_list: list[int]
    smooth_count: list[int]
    tested: int

    def smooth_prob(self, i: int) -> float:
        return self.smooth_count[i] / max(1, self.tested)


def gen_curves_for_D(args):
    D, target_count, pmax_bits, seed = args
    """Search 256-bit p = (t^2 + |D|) / 4 prime, return [(p, t, n), ...]."""
    rng = random.Random(seed)
    pmax = (1 << pmax_bits) - 1
    pmin = 1 << (pmax_bits - 1)
    bound = 2 * int(math.isqrt(pmax))
    D_abs = abs(D)
    max_attempts = target_count * 10000  # bail far before this
    r8 = D_abs & 7
    # Mod-8 feasibility for odd prime p > 2 with 4*p = t^2 + D_abs:
    if r8 not in (0, 3, 4) and pmin > 2:
        return (D, [])
    if r8 == 3:
        t_mask, t_req = 1, 1
    elif r8 == 0:
        t_mask, t_req = 3, 2
    else:
        t_mask, t_req = 3, 0
    found = []
    attempt = 0
    seen_p = set()
    randrange = rng.randrange
    lo = bound // 2
    while len(found) < target_count and attempt < max_attempts:
        attempt += 1
        # Sample t in [bound/2, bound] (positive half); -t gives same p
        t = randrange(lo, bound)
        if (t & t_mask) != t_req:
            continue
        p = (t * t + D_abs) >> 2
        if p < pmin or p > pmax or p in seen_p:
            continue
        if miller_rabin(p):
            seen_p.add(p)
            n = p + 1 - t  # n = #E(F_p) for f=1, ordinary CM curve
            if 4 < n:
                found.append((p, t, n))
    return (D, found)


def measure_curves(curves: list[tuple[int, int, int]], u_list: list[int]) -> Histogram:
    smooth_count = [0] * len(u_list)
    for p, t, n in curves:
        for i, u in enumerate(u_list):
            B = max(2, round(int(p) ** (1.0 / u)))
            if is_B_smooth(n, B):
                smooth_count[i] += 1
    return Histogram(u_list=u_list, smooth_count=smooth_count, tested=len(curves))


def main():
    pmax_bits = 256
    target_per_D = 30
    u_list = [4, 6, 8]

    HEEDNER = [-3, -4, -7, -8, -11, -19, -43, -67, -163]

    print("WARNING: legacy capped smoothness classifier; output is provisional and not exact.")
    print(f"Cryptographic CM smoothness measure:")
    print(f"  pmax_bits = {pmax_bits}")
    print(f"  target curves per D = {target_per_D}")
    print(f"  u_list = {u_list}")
    print(f"  discriminants: Heegner h=1 ({len(HEEDNER)} classes)")
    print()

    args = [(D, target_per_D, pmax_bits, 0xCAFE ^ hash(D)) for D in HEEDNER]

    t0 = time.time()
    with mp.Pool(processes=min(len(HEEDNER), 4)) as pool:
        results = pool.map(gen_curves_for_D, args)
    t1 = time.time()
    print(f"  generated all curves in {t1 - t0:.1f}s (parallelism 4)")

    # Per-D histograms
    print()
    print(f"{'D':>6} | {'curves':>7} | " + " | ".join(f"u={u} meas vs rho" for u in u_list))
    all_curves = []
    for D, curves in results:
        all_curves.extend(curves)
        h = measure_curves(curves, u_list)
        cells = []
        for i, u in enumerate(u_list):
            cell = f"{h.smooth_prob(i):.3f} vs {rho_ref(u):.2e}"
            cells.append(cell)
        print(f"{D:>6} | {len(curves):>7} | " + " | ".join(cells))

    print()
    H_agg = measure_curves(all_curves, u_list)
    for i, u in enumerate(u_list):
        print(f"AGG u={u}: {H_agg.smooth_prob(i):.3f}  vs  rho={rho_ref(u):.2e}")

    # Uniform baseline: 1024 random 256-bit primes
    print()
    print("Uniform random baseline (1024 256-bit primes, t uniform in Hasse):")
    rng = random.Random(0xDEADBEEF)
    uniform_curves = []
    seen = set()
    while len(uniform_curves) < 1024:
        p = rng.randrange(1 << 255, 1 << 256)
        if p in seen:
            continue
        bound = 2 * int(math.isqrt(p))
        t = rng.randrange(0, bound)
        n = p + 1 - t
        if n > 4:
            seen.add(p)
            uniform_curves.append((p, t, n))
            if len(uniform_curves) >= 1024:
                break
    Hu = measure_curves(uniform_curves, u_list)
    for i, u in enumerate(u_list):
        print(f"  u={u}: {Hu.smooth_prob(i):.3f}  vs  rho={rho_ref(u):.2e}")

    # Save raw data for reproducibility
    out_lines = ["# p, t, n, u-list smooth flags"]
    for D, curves in results:
        for p, t, n in curves:
            flags = []
            for u in u_list:
                B = max(2, round(int(p) ** (1.0 / u)))
                flags.append("1" if is_B_smooth(n, B) else "0")
            out_lines.append(f"{D},{p:x},{t},{n:x}," + ",".join(flags))
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "cm_crypto_data.tsv")
    with open(out_path, "w") as f:
        f.write("\n".join(out_lines) + "\n")
    print()
    print(f"raw data -> cm_crypto_data.tsv ({len(all_curves) + len(uniform_curves)} rows)")


if __name__ == "__main__":
    main()
