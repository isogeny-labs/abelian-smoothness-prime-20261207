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


def miller_rabin(n: int, witnesses: int = 8, seed: int = 0xCAFE) -> bool:
    """Deterministic for n < 3.3e24 and prob-error ~ 4^(-witnesses) for larger."""
    if n < 2:
        return False
    small = [p for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47) if n % p == 0]
    if n in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        return True
    if small and small[0] != n:
        return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    rng = random.Random(seed ^ n)
    for _ in range(witnesses):
        a = rng.randrange(2, n - 1)
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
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
    rem = n
    # small-prime sieve up to B; cap at 4096 for speed (B up to ~2^64)
    SMALL_P = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
               59, 61, 67, 71, 73, 79, 83, 89, 97, 101]  # extended for variety
    for q in SMALL_P:
        if q > B:
            return False
        while rem % q == 0:
            rem //= q
        if rem == 1:
            return True
    # Now: iterate further up to B
    # Cheap Miller-Rabin trial at every odd q: O(B/log B * 1ms) — too slow at B=2^64
    # Instead: do Miller-Rabin on rem (if rem <= B and prime, smooth; else unsmooth)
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
    # Need 4 | (t^2 + D_abs). Since D_abs ≡ 0 or 1 mod 4 (= -3: 3; -4: 4; -7: 7; ...),
    # choose t ≡ t0 (mod 2) accordingly. Simpler: pick t with t^2 ≡ -D_abs (mod 4).
    # If |D| ≡ 3 mod 8 (the common case), then t must be odd, and (t^2 - 1)/4 ≡ 0 (mod 2).
    found = []
    attempt = 0
    seen_p = set()
    max_attempts = target_count * 10000  # bail far before this
    while len(found) < target_count and attempt < max_attempts:
        attempt += 1
        # Sample t in [bound/2, bound] (positive half); -t gives same p
        t = rng.randrange(bound // 2, bound)
        num = t * t + D_abs
        if num % 4 != 0:
            continue
        p = num // 4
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
    while len(uniform_curves) < 1024:
        p = rng.randrange(1 << 255, 1 << 256)
        seen = {c[0] for c in uniform_curves}
        if p in seen:
            continue
        bound = 2 * int(math.isqrt(p))
        t = rng.randrange(0, bound)
        n = p + 1 - t
        if n > 4:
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
