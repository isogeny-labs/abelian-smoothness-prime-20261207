"""
cm_crypto_search.py — actively search for 256-bit p where #E(F_p) is
B-smooth at u=4 (B=2^64). For each Heegner class with f=1, collect a
broad sample of (p, t), test for 2^64-smooth n — the operative bound for
ECDSA-grade sub-exponential Pohlig-Hellman on a 256-bit curve group.
Output: number of candidates swept, number of smooth hits, time elapsed.
A hit IS a deployed-curve-grade ECDLP instance where Pohlig-Hellman
collapses the problem to a 2^32-DLP per factor.
"""

from __future__ import annotations

import math
import multiprocessing as mp
import os
import random
import time

from cm_cryptographic import miller_rabin, is_B_smooth

HEEDNER = [-3, -4, -7, -8, -11, -19, -43, -67, -163]  # CM h=1 Heegner discriminants


SAMPLE_PER_D = 1000   # Lots of candidates; depends on MR speed
U = 4                 # B = round(p^{1/4}) ≈ 2^64 for p ≈ 2^256


def search_one_D(args):
    D, sample_cap, pmax_bits, seed = args
    rng = random.Random(seed)
    pmax = (1 << pmax_bits) - 1
    pmin = 1 << (pmax_bits - 1)
    bound = 2 * int(math.isqrt(pmax))
    D_abs = abs(D)
    max_attempts = sample_cap * 50  # ~50 candidates per prime
    r8 = D_abs & 7
    if r8 not in (0, 3, 4) and pmin > 2:
        return (D, max_attempts, [], [])
    if r8 == 3:
        t_mask, t_req = 1, 1
    elif r8 == 0:
        t_mask, t_req = 3, 2
    else:
        t_mask, t_req = 3, 0

    found_primes = []
    smooth_hits = []  # (p, t, n, B)
    attempts = 0
    randrange = rng.randrange
    lo = bound // 4
    while attempts < max_attempts and len(found_primes) < sample_cap:
        attempts += 1
        t = randrange(lo, bound)  # sample spread
        if (t & t_mask) != t_req:
            continue
        p = (t * t + D_abs) >> 2
        if p < pmin or p > pmax:
            continue
        if miller_rabin(p):
            n = p + 1 - t
            if n > 4:
                found_primes.append((p, t, n))
                B = max(2, round(int(p) ** (1.0 / U)))
                if is_B_smooth(n, B):
                    smooth_hits.append((p, t, n, B))
    return (D, attempts, found_primes, smooth_hits)


def main():
    import time
    print("WARNING: uses the legacy capped classifier from cm_cryptographic.py;")
    print("zero hits are provisional and are NOT evidence about smoothness.")
    print(f"Cryptographic CM curves searched at u={U} (B≈2^64 for 256-bit p):")
    print(f"  sample_per_D = {SAMPLE_PER_D}")
    print(f"  discriminants: Heegner h=1 ({len(HEEDNER)} classes)")
    print(f"  pmax_bits = 256, lower bound 2^255, upper bound 2^256 - 1")
    print()

    args = [(D, SAMPLE_PER_D, 256, 0xCAFE ^ (hash(D) & 0xFFFF)) for D in HEEDNER]
    t0 = time.time()
    with mp.Pool(processes=min(len(HEEDNER), 4)) as pool:
        results = pool.map(search_one_D, args)
    t1 = time.time()
    total_attempts = 0
    total_curves = 0
    total_smooth = 0
    print(f"  accumulated in {t1 - t0:.1f}s")
    print()
    print(f"{'D':>6} | {'attempts':>9} | {'curves':>7} | {'smooth':>7} | rate smooth vs rho(u={U})")
    for D, attempts, curves, hits in results:
        total_attempts += attempts
        total_curves += len(curves)
        total_smooth += len(hits)
        rate = (len(hits) / max(1, len(curves)))
        rho = 0.00491  # at u=4
        print(f"{D:>6} | {attempts:>9} | {len(curves):>7} | {len(hits):>7} | {rate:.4f} vs {rho:.2e}")

    print()
    rate_overall = total_smooth / max(1, total_curves)
    rho = 0.00491
    print(f"TOTAL  attempts={total_attempts}  curves={total_curves}  smooth={total_smooth}")
    print(f"overall smooth rate = {rate_overall:.4f}  vs  rho(u={U})={rho:.2e}")

    # Save any smooth hits
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "cm_crypto_smooth.tsv")
    with open(out_path, "w") as f:
        f.write("D p t n B\n")
        for D, _, _, hits in results:
            for p, t, n, B in hits:
                f.write(f"{D} {p:x} {t} {n:x} {B}\n")
    print()
    if total_smooth > 0:
        print(f"Smooth CM curves found at u={U}: {total_smooth}")
        for D, _, _, hits in results:
            for p, t, n, B in hits[:5]:
                print(f"  D={D} p={p:x} t={t} #E(F_p)={n:x} (B={B})")
    else:
        print(f"No smooth CM curves found in {total_attempts} attempts.")


if __name__ == "__main__":
    main()
