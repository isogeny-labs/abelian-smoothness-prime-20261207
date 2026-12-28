"""
cm_smoothness.py — small numeric check on whether the #CM of small |D_f|
makes #E(F_p) measurably smoother than a uniformly random number in the
Hasse interval, at a fixed smoothness bound B = round(p^{1/u}).

For each candidate curve E/F_p (built via the CM method for a given
fundamental discriminant D_f and conductor f), compute the exact group
order n = #E(F_p) = p + 1 - t (where t is the trace of Frobenius) and
record whether n is B-smooth for u in {3, 4, 6, 8, 12}. Compare against
two baselines:
  (1) "uniform n in the Hasse interval" — sample uniformly random integers
      in [p+1-2*sqrt(p), p+1+2*sqrt(p)] and test;
  (2) "Dickman rho(u)"  — the analytic smoothness probability for a random
      integer of size p at bound B = round(p^{1/u}).

The question is: does the CM representation on E (= the imaginary-quadratic
order O_K = Z + f*O_D acting on E via [α]P) give a *structural* smoothness
advantage on n = #E(F_p) that the cm-ecdlp-campaign's exhaustive sweep
hinted at but did not pin down per-class?

If the answer is no (smoothness probability matches Dickman), this is a
per-class replication of cm-ecdlp-campaign §4 "flat incidence".

If the answer is yes (a specific |D_f| bucket — say |D_f| <= 8 — shows
materially higher smoothness), the CM representation does derive
smoothness and would be a concrete structural advantage to record.
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
import math
from functools import lru_cache
from itertools import chain
import os
import random
import sys
import time
from collections import defaultdict
from dataclasses import dataclass

from _native_accel import NATIVE, U64_MAX


# ---------------------------------------------------------------------------
# Imaginary-quadratic class-number helpers (small discriminants only)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Discriminant:
    D: int  # fundamental discriminant, < 0
    h: int  # class number
    label: str


# Sieve of Eratosthenes up to N (odd-only bytearray strided slice assignment)
def sieve(N: int) -> list[int]:
    if N < 2:
        return []
    if N == 2:
        return [2]
    half = (N - 1) >> 1
    s = bytearray(b"\x01") * (half + 1)
    s[0] = 0
    limit = (math.isqrt(N) - 1) >> 1
    for i in range(1, limit + 1):
        if s[i]:
            p = (i << 1) + 1
            start = (p * p - 1) >> 1
            s[start::p] = bytes((half - start) // p + 1)
    return [2] + [(i << 1) + 1 for i, b in enumerate(s) if b]


_SMALL_PRIMES = sieve(5000)
_SMALL_PRIME_SET = frozenset(_SMALL_PRIMES)
_ODD_SMALL_PRIMES = tuple(_SMALL_PRIMES[1:])


def _build_odd_primorial_table(max_b: int, odd_primes: tuple[int, ...]) -> tuple[int, ...]:
    table = [1] * (max_b + 1)
    acc = 1
    idx = 0
    n_primes = len(odd_primes)
    for b in range(3, max_b + 1):
        if idx < n_primes and odd_primes[idx] == b:
            acc *= b
            idx += 1
        table[b] = acc
    return tuple(table)


def _build_product_tree(primes_slice: tuple[int, ...]):
    n = len(primes_slice)
    if n == 1:
        return (primes_slice[0], None, None)
    mid = n >> 1
    left = _build_product_tree(primes_slice[:mid])
    right = _build_product_tree(primes_slice[mid:])
    return (left[0] * right[0], left, right)


def _extract_tree_primes(node, g: int, out: list[int]) -> None:
    prod, left, right = node
    if left is None:
        out.append(prod)
        return
    gl = math.gcd(g, left[0])
    if gl > 1:
        _extract_tree_primes(left, gl, out)
    gr = g // gl
    if gr > 1:
        _extract_tree_primes(right, gr, out)


_ODD_PRIMORIAL_AT = _build_odd_primorial_table(5000, _ODD_SMALL_PRIMES)
_ODD_PRIMORIAL_5000 = _ODD_PRIMORIAL_AT[5000]
_MR_WHEEL_251 = _ODD_PRIMORIAL_AT[251]
_ODD_PRIME_TREE = _build_product_tree(_ODD_SMALL_PRIMES)

# Medium prime chunks covering (5000, 65536] (4 chunks for minimal bigint-GCD overhead):
# 65537^4 = 18_447_870_795_907_694_593 > 2^64.
_PRIMES_65K = tuple(sieve(65536)[len(_SMALL_PRIMES):])
_CHUNK_SIZE_65K = (len(_PRIMES_65K) + 3) // 4
_CHUNKS_65K: tuple[tuple[int, int, int, tuple[int, ...]], ...] = tuple(
    (
        chunk[0],
        chunk[-1],
        math.prod(chunk),
        chunk,
    )
    for chunk in (
        _PRIMES_65K[i : i + _CHUNK_SIZE_65K]
        for i in range(0, len(_PRIMES_65K), _CHUNK_SIZE_65K)
    )
)
_P65K_NEXT = 65_537
_P65K_SQ = _P65K_NEXT * _P65K_NEXT          # 4_295_098_369
_P65K_CUBE = _P65K_SQ * _P65K_NEXT          # 281_487_861_809_153
_P65K_FOURTH = _P65K_SQ * _P65K_SQ          # 18_447_870_795_907_694_593 (> 2^64)

# Sorenson & Webster (2015) deterministic 12-prime bound (> 2^78)
_DET_MR_LIMIT = 318_665_857_834_031_151_167_461
_SINCLAIR_U64_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_FIRST_12_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def primes(a: int, b: int) -> list[int]:
    """Primes in [a, b]. Fast binary-search slice over precomputed small primes."""
    if a > b or b < 2:
        return []
    lo = bisect_left(_SMALL_PRIMES, a)
    hi = bisect_right(_SMALL_PRIMES, b)
    return _SMALL_PRIMES[lo:hi]


def kronecker(a: int, b: int) -> int:
    """Kronecker symbol (a/b), supporting negative discriminants and general integers."""
    if b == 0:
        return 1 if abs(a) == 1 else 0
    if b == -1:
        return -1 if a < 0 else 1
    if b == 1:
        return 1
    if b == -2:
        if not (a & 1):
            return 0
        sign = -1 if a < 0 else 1
        return sign if (a & 7) in (1, 7) else -sign
    sign = 1
    if b < 0:
        b = -b
        if a < 0:
            sign = -1
    if not (b & 1):
        if not (a & 1):
            return 0
        tz = (b & -b).bit_length() - 1
        b >>= tz
        if (tz & 1) and ((a & 7) in (3, 5)):
            sign = -sign
    if b == 1:
        return sign
    return sign * _jacobi(a % b, b)


def _jacobi(a: int, n: int) -> int:
    if n <= 0 or not (n & 1):
        raise ValueError("Jacobi symbol requires n>0 odd")
    a %= n
    result = 1
    while a:
        if not (a & 1):
            tz = (a & -a).bit_length() - 1
            a >>= tz
            if (tz & 1) and ((n & 7) in (3, 5)):
                result = -result
        a, n = n, a
        if (a & 3) == 3 and (n & 3) == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def class_number(D: int) -> int:
    """Reference class numbers for the imaginary-quadratic discriminants we
    use. Heegner table from Stark–Heegner; the non-Heegner values (all h=2)
    are from standard tables. We accept a KeyError if someone adds a
    discriminant we have not pre-tabulated; the experiment is small enough
    that this is a feature, not a bug."""
    table = {
        # Heegner discriminants, h = 1
        -3: 1, -4: 1, -7: 1, -8: 1, -11: 1, -19: 1,
        -43: 1, -67: 1, -163: 1,
        # h = 2 (closed imaginary-quadratic orders)
        -15: 2, -20: 2, -24: 2, -35: 2, -40: 2, -51: 2, -52: 2,
        -88: 2, -91: 2, -123: 2, -148: 2, -187: 2, -232: 2,
        -235: 2, -267: 2, -403: 2, -427: 2,
    }
    return table[D]	


# Imaginary-quadratic values used in the experiment. Each is a fundamental
# discriminant (D_f = D when f=1) with explicit class number h(D):
CM_CLASSES: list[Discriminant] = [
    Discriminant(D=-3,   h=1, label="h(-3)=1   (j=0)"),
    Discriminant(D=-4,   h=1, label="h(-4)=1   (j=1728)"),
    Discriminant(D=-7,   h=1, label="h(-7)=1   (Heegner)"),
    Discriminant(D=-8,   h=1, label="h(-8)=1   (Heegner)"),
    Discriminant(D=-11,  h=1, label="h(-11)=1  (Heegner)"),
    Discriminant(D=-19,  h=1, label="h(-19)=1  (Heegner)"),
    Discriminant(D=-43,  h=1, label="h(-43)=1  (Heegner)"),
    Discriminant(D=-67,  h=1, label="h(-67)=1  (Heegner)"),
    Discriminant(D=-163, h=1, label="h(-163)=1 (Heegner)"),
    # Non-Heegner examples (h > 1):
    Discriminant(D=-15,  h=2, label="h(-15)=2  (non-Heegner)"),
    Discriminant(D=-20,  h=2, label="h(-20)=2  (non-Heegner)"),
    Discriminant(D=-24,  h=2, label="h(-24)=2  (non-Heegner)"),
    Discriminant(D=-35,  h=2, label="h(-35)=2  (non-Heegner)"),
    Discriminant(D=-40,  h=2, label="h(-40)=2  (non-Heegner)"),
    Discriminant(D=-51,  h=2, label="h(-51)=2  (non-Heegner)"),
    Discriminant(D=-52,  h=2, label="h(-52)=2  (non-Heegner)"),
    Discriminant(D=-88,  h=2, label="h(-88)=2  (non-Heegner)"),
    Discriminant(D=-91,  h=2, label="h(-91)=2  (non-Heegner)"),
    Discriminant(D=-123, h=2, label="h(-123)=2 (non-Heegner)"),
    Discriminant(D=-148, h=2, label="h(-148)=2 (non-Heegner)"),
    Discriminant(D=-187, h=2, label="h(-187)=2 (non-Heegner)"),
    Discriminant(D=-232, h=2, label="h(-232)=2 (non-Heegner)"),
    Discriminant(D=-235, h=2, label="h(-235)=2 (non-Heegner)"),
    Discriminant(D=-267, h=2, label="h(-267)=2 (non-Heegner)"),
    Discriminant(D=-403, h=2, label="h(-403)=2 (non-Heegner)"),
    Discriminant(D=-427, h=2, label="h(-427)=2 (non-Heegner)"),
]


# ---------------------------------------------------------------------------
# Curve construction: CM-method candidates via t² + |D| f² = 4 p
# ---------------------------------------------------------------------------


def _mr_check_bases(n: int, d: int, s: int, bases: tuple[int, ...]) -> bool:
    nm1 = n - 1
    for a in bases:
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


def is_prime_exact(n: int) -> bool:
    """Exact deterministic primality test for n < 3.18e23 (> 2^78), strong MR above."""
    if n < 2:
        return False
    if NATIVE is not None and n <= U64_MAX:
        return NATIVE.is_prime_u64(n)
    if not (n & 1):
        return n == 2
    if n <= 4999:
        return n in _SMALL_PRIME_SET
    if math.gcd(n, _MR_WHEEL_251) != 1:
        return False
    if n < 66_049:  # 257^2: no prime divisor <= 251 means prime
        return True
    nm1 = n - 1
    s = (nm1 & -nm1).bit_length() - 1
    d = nm1 >> s
    if n < 1_373_653:
        return _mr_check_bases(n, d, s, (2, 3))
    if n < 25_326_001:
        return _mr_check_bases(n, d, s, (2, 3, 5))
    if n < 3_215_031_751:
        return _mr_check_bases(n, d, s, (2, 3, 5, 7))
    if n < 2_152_302_898_747:
        return _mr_check_bases(n, d, s, (2, 3, 5, 7, 11))
    if n < 341_550_071_728_321:
        return _mr_check_bases(n, d, s, (2, 3, 5, 7, 11, 13, 17))
    if n < (1 << 64):
        return _mr_check_bases(n, d, s, _SINCLAIR_U64_BASES)
    return _mr_check_bases(n, d, s, _FIRST_12_PRIMES)


def miller_rabin(n: int, witnesses: int = 12, seed: int = 0xC0FFEE) -> bool:
    if n < 2:
        return False
    if not (n & 1):
        return n == 2
    if n <= 4999:
        return n in _SMALL_PRIME_SET
    if (witnesses >= 7 and n < (1 << 64)) or (witnesses >= 12 and n < _DET_MR_LIMIT):
        return is_prime_exact(n)
    if math.gcd(n, _MR_WHEEL_251) != 1:
        return False
    if n < 66_049:
        return True
    nm1 = n - 1
    s = (nm1 & -nm1).bit_length() - 1
    d = nm1 >> s
    if not _mr_check_bases(n, d, s, (2,)):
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


def _sqrt_mod_prime(a: int, p: int) -> int | None:
    """Tonelli-Shanks modular square root of a mod odd prime p."""
    a %= p
    if a == 0:
        return 0
    if pow(a, (p - 1) >> 1, p) != 1:
        return None
    if (p & 3) == 3:
        return pow(a, (p + 1) >> 2, p)
    if (p & 7) == 5:
        v = pow(2 * a, (p - 5) >> 3, p)
        i = (2 * a * v * v) % p
        return (a * v * (i - 1)) % p
    q = p - 1
    s = (q & -q).bit_length() - 1
    q >>= s
    z = 2
    while pow(z, (p - 1) >> 1, p) == 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(a, q, p)
    r = pow(a, (q + 1) >> 1, p)
    while t != 1:
        i = 1
        tt = (t * t) % p
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def cornacchia_cm_norm(D_abs: int, p: int) -> tuple[int, int] | None:
    """Solve 4*p = t^2 + D_abs * v^2 in positive integers (t, v) via Cornacchia."""
    if p < 2 or D_abs <= 0 or D_abs >= 4 * p:
        return None
    if NATIVE is not None and p <= U64_MAX and D_abs <= U64_MAX:
        return NATIVE.cornacchia_cm_norm_u64(D_abs, p)
    if (D_abs & 3) not in (0, 3):
        return None
    if p == 2:
        rem = 8 - D_abs
        if rem > 0:
            t = math.isqrt(rem)
            if t * t == rem:
                return (t, 1)
        return None
    r = _sqrt_mod_prime(-D_abs, p)
    if r is None:
        return None
    if (r & 1) != (D_abs & 1):
        r = p - r
    a = 2 * p
    b = r
    limit = math.isqrt(4 * p)
    while b > limit:
        a, b = b, a % b
    rem = 4 * p - b * b
    if rem <= 0 or rem % D_abs != 0:
        return None
    v2 = rem // D_abs
    v = math.isqrt(v2)
    if v * v != v2:
        return None
    return (b, v)


def trace_candidates(D_f: int, f: int, pmax: int, n_per: int = 200,
                     rng: random.Random | None = None) -> list[tuple[int, int]]:
    """Return (t, p) for |t| <= 2 sqrt(pmax) with p = (t² + |D_f| f²)/4 prime."""
    if rng is None:
        rng = random.Random(0xDEADBEEF)
    bound = int(2 * math.isqrt(pmax))
    D_abs = abs(D_f) * f * f
    randrange = rng.randrange
    lo, hi = -bound, bound + 1
    r8 = D_abs & 7
    # Mod-8 feasibility for odd prime p >= 5 with 4*p = t^2 + D_abs:
    # r8 in {1,2,5,6} -> 4 never divides t^2 + D_abs;
    # r8 == 7         -> 4 | (t^2 + D_abs) forces 8 | (t^2 + D_abs), so p is always even.
    if r8 not in (0, 3, 4):
        for _ in range(n_per):
            randrange(lo, hi)
        return []
    if r8 == 3:
        t_mask, t_req = 1, 1
    elif r8 == 0:
        t_mask, t_req = 3, 2
    else:  # r8 == 4
        t_mask, t_req = 3, 0
    out: list[tuple[int, int]] = []
    seen_p: set[int] = set()
    for _ in range(n_per):
        t = randrange(lo, hi)
        if (t & t_mask) != t_req:
            continue
        p = (t * t + D_abs) >> 2
        if p < 5 or p in seen_p:
            continue
        if is_prime_exact(p):
            seen_p.add(p)
            out.append((t, p))
    return out


# ---------------------------------------------------------------------------
# Smoothness check and exact factorization
# ---------------------------------------------------------------------------


@lru_cache(maxsize=1)
def _trial_primes() -> list[int]:
    # Fallback sieve for integers >= _DET_MR_LIMIT (~3.18e23).
    return sieve(1 << 22)


def _brent_rho(n: int) -> int:
    """Deterministic Brent-Pollard rho factor split for odd composite n >= 25_030_009."""
    r = math.isqrt(n)
    if r * r == n:
        return r
    gcd = math.gcd
    for c in range(1, 256):
        y = 2
        m = 128
        g = 1
        q = 1
        r_step = 1
        x = 2
        ys = 2
        while g == 1:
            x = y
            rem_adv = r_step
            while rem_adv >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                rem_adv -= 4
            while rem_adv:
                y = (y * y + c) % n
                rem_adv -= 1
            k = 0
            while k < r_step and g == 1:
                ys = y
                limit = m if m < (r_step - k) else (r_step - k)
                blocks = limit >> 2
                for _ in range(blocks):
                    y1 = (y * y + c) % n
                    y2 = (y1 * y1 + c) % n
                    y3 = (y2 * y2 + c) % n
                    y = (y3 * y3 + c) % n
                    d01 = ((x - y1) * (x - y2)) % n
                    d23 = ((x - y3) * (x - y)) % n
                    q = (q * ((d01 * d23) % n)) % n
                for _ in range(limit & 3):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += m
            r_step <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
    for d in range(5003, r + 1, 2):
        if n % d == 0:
            return d
    return n


def _factor_large_rec(m: int, fac: dict[int, int]) -> None:
    if m < 25_030_009 or is_prime_exact(m):
        fac[m] = fac.get(m, 0) + 1
        return
    d = _brent_rho(m)
    _factor_large_rec(d, fac)
    _factor_large_rec(m // d, fac)


def factor_exact(n: int) -> dict[int, int]:
    """Exact prime factorization {prime: multiplicity} for 1 <= n < 3.18e23."""
    if n <= 1:
        return {}
    if NATIVE is not None and n <= U64_MAX:
        return NATIVE.factor_u64(n)
    if n >= _DET_MR_LIMIT:
        raise ValueError("factor_exact deterministic bound exceeded")
    fac: dict[int, int] = {}
    if not (n & 1):
        tz = (n & -n).bit_length() - 1
        fac[2] = tz
        n >>= tz
    if n == 1:
        return fac
    g = math.gcd(n, _ODD_PRIMORIAL_5000)
    if g > 1:
        small_ps: list[int] = []
        _extract_tree_primes(_ODD_PRIME_TREE, g, small_ps)
        for q in small_ps:
            n //= q
            e = 1
            while n % q == 0:
                n //= q
                e += 1
            fac[q] = e
        if n == 1:
            return fac
    _factor_large_rec(n, fac)
    return fac


def _factor_smooth_brent(m: int, B: int, out: list[int]) -> bool:
    if m < 25_030_009 or is_prime_exact(m):
        if m > B:
            return False
        out.append(m)
        return True
    d = _brent_rho(m)
    q = m // d
    a, b = (d, q) if d >= q else (q, d)
    return _factor_smooth_brent(a, B, out) and _factor_smooth_brent(b, B, out)


def _icbrt(n: int) -> int:
    """Exact floor(n**(1/3)) for n >= 0."""
    if n < 8:
        return 0 if n == 0 else 1
    x = int(n ** (1.0 / 3.0))
    if x < 1:
        x = 1
    while (x + 1) * (x + 1) * (x + 1) <= n:
        x += 1
    while x * x * x > n:
        x -= 1
    return x


def _check_smooth_brent(m: int, B: int) -> bool:
    if m <= B:
        return True
    if m < 25_030_009 or is_prime_exact(m):
        return False
    d = _brent_rho(m)
    q = m // d
    a, b = (d, q) if d >= q else (q, d)
    return _check_smooth_brent(a, B) and _check_smooth_brent(b, B)


def _check_smooth_65k(m: int, B: int, known_composite: bool = False) -> bool:
    """Exact smoothness check when every prime factor of m is >= 65_537 and B > 65_536."""
    if m <= B:
        return True
    if m < _P65K_SQ:
        return False
    if m < _P65K_FOURTH:
        B2 = B * B
        if m > B2:
            B3 = B2 * B
            if m > B3 or m < _P65K_CUBE:
                return False
            lo = (m + B2 - 1) // B2
            if lo < _P65K_NEXT:
                lo = _P65K_NEXT
            hi = _icbrt(m)
            if lo > hi:
                return False
            if hi - lo <= 512 and hi < _P65K_SQ:
                for q1 in range(lo | 1, hi + 1, 2):
                    if m % q1 == 0:
                        return _check_smooth_65k(m // q1, B)
                return False
    if not known_composite and is_prime_exact(m):
        return False
    d = _brent_rho(m)
    q = m // d
    a, b = (d, q) if d >= q else (q, d)
    return _check_smooth_65k(a, B) and _check_smooth_65k(b, B)


def smooth_factors(n: int, B: int) -> list[int]:
    """Prime factors with multiplicity if B-smooth, otherwise the legacy [n]."""
    if n <= 1:
        return []
    if B < 2:
        return [n]
    if NATIVE is not None and n <= U64_MAX:
        b_clamped = B if B <= U64_MAX else U64_MAX
        return NATIVE.smooth_factors_u64(n, b_clamped)
    original = n
    factors: list[int] = []
    if not (n & 1):
        tz = (n & -n).bit_length() - 1
        factors.extend([2] * tz)
        n >>= tz
        if n == 1:
            return factors
    if B < 3:
        return [original]

    primorial = _ODD_PRIMORIAL_AT[B] if B <= 5000 else _ODD_PRIMORIAL_5000
    g = math.gcd(n, primorial)
    if g > 1:
        small_ps: list[int] = []
        _extract_tree_primes(_ODD_PRIME_TREE, g, small_ps)
        for q in small_ps:
            n //= q
            factors.append(q)
            while n % q == 0:
                n //= q
                factors.append(q)
        if n == 1:
            return factors

    if B <= 5000:
        return [original]
    if n < 25_030_009:
        if n <= B:
            factors.append(n)
            return factors
        return [original]
    if n < _DET_MR_LIMIT:
        tail: list[int] = []
        if not _factor_smooth_brent(n, B, tail):
            return [original]
        tail.sort()
        factors.extend(tail)
        return factors

    # Exact fallback for integers >= _DET_MR_LIMIT (~3.18e23)
    for q in chain(_trial_primes()[669:], range((1 << 22) + 1, B + 1, 2)):
        if q > B or q * q > n:
            break
        while n % q == 0:
            factors.append(q)
            n //= q
    if n > B:
        return [original]
    if n > 1:
        factors.append(n)
    return factors


def is_B_smooth(n: int, B: int) -> bool:
    """Return whether every prime factor of a positive integer is at most B."""
    if n <= 0 or B < 1:
        return False
    if n <= B:
        return True
    if NATIVE is not None and n <= U64_MAX:
        return NATIVE.is_b_smooth_u64(n, B)
    if not (n & 1):
        if B < 2:
            return False
        n >>= (n & -n).bit_length() - 1
        if n <= B:
            return True
    if B < 3:
        return False
    if B <= 5000:
        g = math.gcd(n, _ODD_PRIMORIAL_AT[B])
        while g > 1:
            n //= g
            if n <= B:
                return True
            g = math.gcd(n, g)
        return False
    g = math.gcd(n, _ODD_PRIMORIAL_5000)
    while g > 1:
        n //= g
        if n <= B:
            return True
        g = math.gcd(n, g)
    if n < 25_030_009:
        return False
    # Check primality BEFORE scanning 5003..65536 chunks: >55% of surviving cofactors
    # are prime (> B), and composites fail base-2 MR in a single modular pow.
    if n < _DET_MR_LIMIT and is_prime_exact(n):
        return False
    stripped_65k = False
    for min_p, max_p, chunk_prod, chunk_primes in _CHUNKS_65K:
        if min_p > B:
            return False
        if min_p * min_p > n:
            return n <= B
        if max_p <= B:
            g = math.gcd(n, chunk_prod)
            if g > 1:
                stripped_65k = True
                while g > 1:
                    n //= g
                    if n <= B:
                        return True
                    g = math.gcd(n, g)
        else:
            # Partial final chunk covering [min_p, B]
            g = math.gcd(n, chunk_prod)
            if g > 1:
                for q in chunk_primes:
                    if q > B:
                        break
                    if g % q == 0:
                        n //= q
                        while n % q == 0:
                            n //= q
                        if n <= B:
                            return True
            return False
    if B <= 65536:
        return False
    if n < _DET_MR_LIMIT:
        return _check_smooth_65k(n, B, known_composite=not stripped_65k)
    return smooth_factors(n, B)[-1] <= B


# ---------------------------------------------------------------------------
# Baseline: Dickman rho from analytical L_p estimate
# ---------------------------------------------------------------------------


def rho_log_integral(u: float) -> float:
    """Dickman rho via asymptotic series for u in [1, 100]:
       rho(u) ~ u^{-u(1+o(1))} for u > 1.
    Per Canfield–Erdos–Pomerance, for u >= 1.5 the asymptotic is reliable
    to within a few percent relative. We compute it via
       log rho(u) = -u * log u * (1 + O(1/log u))
    for u >= 3 and tabulate for 1.5 <= u < 3.

    Sources: de Bruijn (1966) survey; the explicit closed-form integral is
    hard to compute in pure python without sympy; for our purpose we need
    only the leading asymptotic since the RHS measurements cluster above u=3.
    """
    if u <= 1.0:
        return 1.0
    if u <= 1.5:
        return 0.7  # safe midpoint reference
    if u <= 2.0:
        return 0.306853  # rho(2)
    if u <= 3.0:
        return 0.0486  # rho(3) reference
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


# ---------------------------------------------------------------------------
# Experiment
# ---------------------------------------------------------------------------


@dataclass
class Row:
    D: int
    f: int
    h: int
    p: int
    t: int
    n: int  # #E(F_p) = p + 1 - t

    @property
    def bits(self) -> int:
        return self.n.bit_length()


def run(D: int, f: int, pmax_bits: int, n_curves: int,
        u_list: list[int], rng: random.Random) -> list[Row]:
    pmax = 1 << pmax_bits
    rows: list[Row] = []
    h = class_number(D)
    candidates = trace_candidates(D, f, pmax, n_curves, rng)
    for t, p in candidates:
        n = p + 1 - t
        if n <= 4:
            continue
        rows.append(Row(D=D, f=f, h=h, p=p, t=t, n=n))
    return rows


def smoothness_table(all_rows: list[Row], bucket_size: int = 512) -> None:
    u_list = [3, 4, 6, 8, 12]
    # Bucket by |D_f|/|D| and by h(D)
    by_D: dict[int, list[Row]] = defaultdict(list)
    for r in all_rows:
        by_D[r.D].append(r)

    print(f"\n{'D_f':>8} | {'h':>2} | {'curves':>7} | " +
          " | ".join(f"u={u} smooth (meas vs rho)" for u in u_list))

    def rho_meas(rows: list[Row], u: int) -> tuple[float, float, int]:
        B_per_row = []
        smooth_count = 0
        tested = 0
        for r in rows:
            B = max(2, round(r.p ** (1.0 / u)))
            if is_B_smooth(r.n, B):
                smooth_count += 1
            tested += 1
        rho = rho_log_integral(u)
        return (smooth_count / max(1, tested), rho, tested)

    for D in CM_CLASSES:
        rows = by_D.get(D.D, [])
        if not rows:
            continue
        cells = []
        for u in u_list:
            meas, rho_ref, _ = rho_meas(rows, u)
            cells.append(f"{meas:6.3f}  vs  {rho_ref:.2e}")
        print(f"{D.D:>8} | {D.h:>2} | {len(rows):>7} | " + " | ".join(cells))

    # Aggregate (all D)
    print()
    cells = []
    for u in u_list:
        meas, rho_ref, _ = rho_meas(all_rows, u)
        cells.append(f"{meas:6.3f}  vs  {rho_ref:.2e}")
    print(f"{'AGG (all)':>8} |    | {len(all_rows):>7} | " + " | ".join(cells))

    # Baselines: uniform random integer in the Hasse window vs CM curves
    print()
    rng = random.Random(0xFEEDBEEF)
    cells = []
    for u in u_list:
        # Sample 10000 random n in the Hasse window of a random ~64-bit p
        # then test smoothness against the corresponding bound.
        counter = 0
        tested = 0
        batch_ns: list[int] = []
        batch_bs: list[int] = []
        for _ in range(10000):
            p_bits = 64
            p = rng.randrange(1 << (p_bits - 1), 1 << p_bits) | 1
            bound = 2 * int(math.isqrt(p))
            t = rng.randrange(-bound, bound + 1)
            n = p + 1 - t
            if n <= 4:
                continue
            B = max(2, round(int(p) ** (1.0 / u)))
            tested += 1
            if NATIVE is not None and n <= U64_MAX and B <= U64_MAX:
                batch_ns.append(n)
                batch_bs.append(B)
            elif is_B_smooth(n, B):
                counter += 1
        if batch_ns and NATIVE is not None:
            counter += sum(NATIVE.is_b_smooth_batch_u64(batch_ns, batch_bs))
        meas = counter / max(1, tested)
        rho_ref = rho_log_integral(u)
        cells.append(f"{meas:6.3f}  vs  {rho_ref:.2e}")
    print(f"{'uniform':>8} |    | {10000:>7} | " + " | ".join(cells))


def anom_census(rows: list[Row]) -> None:
    """"A second sanity check: t = ±1 cases would be the Smart-curve regime.
    Out of curiosity, count them in the CM-built sample; they'd give
    instantaneous ECDLP via the formal logarithm (not the smoothness
    question) but they would dominate any B-smoothness statistic since
    n = p."""
    anom = [r for r in rows if r.t == 1]
    print(f"\nAnomalous CM curves found in the sample: {len(anom)} / {len(rows)}")


def main() -> None:
    rng = random.Random(0xCAFE)
    f_choices = [1, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]  # conductors
    pmax_bits = 60   # 60-bit primes (well above the toy point; far below 256-bit)
    n_curves_per_D = 1000
    all_rows: list[Row] = []
    t0 = time.time()
    for D in CM_CLASSES:
        for f in f_choices:
            rows = run(D.D, f, pmax_bits, n_curves_per_D // len(f_choices), [3, 4, 6, 8, 12], rng)
            all_rows.extend(rows)
    t1 = time.time()
    print(f"Generated {len(all_rows)} CM curves in {t1-t0:.1f}s")
    anom_census(all_rows)
    smoothness_table(all_rows)


if __name__ == "__main__":
    main()
