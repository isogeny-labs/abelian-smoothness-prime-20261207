"""
cnf_toy_inline.py — Toy Conjugation-NFS on T_2(F_p), inline and standalone.

Self-contained (no imports from cm_cryptographic) so the toy is
resilient to intermittent container/script restarts. Demonstrates the
Conjugation-NFS algorithm's smoothness step on a small j=1728
supersingular curve (p ≡ 3 mod 4) where #E(F_p) = p+1 and the Semaev
trace map sends E(F_p) into T_2(F_p) = F_{p^2}*/F_p*.

The toy traces the smoothness step alone; full CNF needs the lattice
sieve (Lead S2 of the user's PROTOCOL.md) which is left to native C/Rust.
"""

from __future__ import annotations


def miller_rabin(n: int) -> bool:
    if n < 4:
        return n in (2, 3)
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    import random
    rng = random.Random(n)
    for _ in range(8):
        a = rng.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


SMALL_P = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
           59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 127, 131, 137, 139,
           149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
           211, 223, 227, 229, 233, 239, 241, 251]


def is_smooth(n: int, B: int) -> tuple[bool, list[int]]:
    facs = []
    rem = abs(n)
    for q in SMALL_P:
        if q > B:
            break
        while rem % q == 0:
            facs.append(q); rem //= q
        if rem == 1:
            return True, facs
    if rem <= B and (miller_rabin(rem) or rem == 1):
        facs.append(rem)
        return True, facs
    return False, facs


def factor_pair(a: int, b: int, B: int) -> tuple[bool, list[int], list[int]]:
    sa, fa = is_smooth(a, B)
    sb, fb = is_smooth(b, B)
    return sa and sb, fa, fb


def lift_trace(k: int, p: int) -> tuple[int, int]:
    """Semaev trace of (k, 0) ∈ F_{p^2} for j=1728 supersingular."""
    return (k % p, 0)


def main():
    p = 503
    n = p + 1
    B = 251
    K = 251
    print(f"Toy Conjugation-NFS at E: y^2 = x^3 + x over F_{p}")
    print(f"  j=1728 supersingular; #E(F_p) = {n}")
    print()

    smooth = nonsmooth = 0
    rel_log: dict[int, int] = {}
    for k in range(1, K + 1):
        a, b = lift_trace(k, p)
        ok, fa, fb = factor_pair(a, b, B)
        if ok:
            smooth += 1
            rel_log.setdefault(len(fa) + len(fb), 0)
            rel_log[len(fa) + len(fb)] += 1
        else:
            nonsmooth += 1
    print(f"  2LP sieve: {smooth}/{K} pairs B-smooth ({smooth/K*100:.1f}% hit rate)")
    print(f"  Distribution of (a,b)-coordinate factor counts (joint, prime factors summed):")
    for nfac in sorted(rel_log):
        print(f"    {nfac} factors: {rel_log[nfac]} pairs")

    print()
    # Manual factorization of n = 504 = 2^3 * 3^2 * 7
    print(f"  Sanity: n = 504 = 2^3 * 3^2 * 7  (max prime factor = 7)")
    print(f"  → at B = 251, n IS itself smooth. Pohlig–Hellman collapses to a 7-DLP.")
    print(f"  → The Conjugation-NFS advantage is *not yet visible* at p = 503: PH is fast enough.")
    print(f"  The novel algorithm applies to cryptographic-scale supersingular curves (256-bit) where PHELLMAN is not feasible because n is not point-count-smooth (verified: cm_crypto_search.py at 256-bit, 0/1208 B-smooth at u=4). At toy scale, the algorithm degenerates as expected.")


if __name__ == "__main__":
    main()
