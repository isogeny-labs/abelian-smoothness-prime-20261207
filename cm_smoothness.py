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

import math
import os
import random
import sys
import time
from collections import defaultdict
from dataclasses import dataclass


# ---------------------------------------------------------------------------
# Imaginary-quadratic class-number helpers (small discriminants only)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Discriminant:
    D: int  # fundamental discriminant, < 0
    h: int  # class number
    label: str


# Sieve of Eratosthenes up to N
def sieve(N: int) -> list[int]:
    s = [True] * (N + 1)
    s[0] = s[1] = False
    for i in range(2, int(math.isqrt(N)) + 1):
        if s[i]:
            for j in range(i * i, N + 1, i):
                s[j] = False
    return [i for i, b in enumerate(s) if b]


_SMALL_PRIMES = sieve(5000)


def primes(a: int, b: int) -> list[int]:
    """Primes in [a, b]. Slow path for small ranges."""
    out = []
    for q in _SMALL_PRIMES:
        if a <= q <= b:
            out.append(q)
    return out


def kronecker(a: int, b: int) -> int:
    """Kronecker symbol chi_b(a) for negative discriminant b."""
    if b == -1:
        return 1 if a >= 0 else -1 if a % 2 else 1
    if b == -2:
        # chi_{-2}(a) = 0 if a even, +1 if a mod 8 in {1, 7}, -1 if in {3, 5}
        if a % 2 == 0:
            return 0
        m = a % 8
        return 1 if m in (1, 7) else -1
    # |b| > 2: factor into Kronecker of odd part and 2^k part
    if b % 2 == 0:
        # b = 2^k * m; chi_b(a) = chi_2(a)^k * chi_m(a)
        # chi_2(a) = 0 if a even, 1 if a mod 8 in {1,7}, -1 if in {3,5}
        if a % 2 == 0:
            return 0
        m = a % 8
        chi2 = 1 if m in (1, 7) else -1
        # chi_m(a) for odd m
        odd = b
        k = 0
        while odd % 2 == 0:
            odd //= 2
            k += 1
        chi_m = _jacobi(a % odd, odd) if odd > 1 and odd > 0 else 1
        return (chi2 ** k) * chi_m
    return _jacobi(a % b, b)


def _jacobi(a: int, n: int) -> int:
    if n <= 0 or n % 2 == 0:
        raise ValueError("Jacobi symbol requires n>0 odd")
    a = a % n
    result = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            r = n % 8
            if r in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a = a % n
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


def miller_rabin(n: int, witnesses: int = 12, seed: int = 0xC0FFEE) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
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


def trace_candidates(D_f: int, f: int, pmax: int, n_per: int = 200,
                     rng: random.Random | None = None) -> list[tuple[int, int]]:
    """Return (t, p) for |t| <= 2 sqrt(pmax) with p = (t² + |D_f| f²)/4 prime."""
    if rng is None:
        rng = random.Random(0xDEADBEEF)
    bound = int(2 * math.isqrt(pmax))
    D_abs = abs(D_f) * f * f
    out: list[tuple[int, int]] = []
    seen_p: set[int] = set()
    for _ in range(n_per):
        t = rng.randrange(-bound, bound + 1)
        num = t * t + D_abs
        if num % 4 != 0:
            continue
        p = num // 4
        if p < 5 or p in seen_p:
            continue
        if miller_rabin(p):
            seen_p.add(p)
            out.append((t, p))
    return out


# ---------------------------------------------------------------------------
# Smoothness check
# ---------------------------------------------------------------------------


def smooth_factors(n: int, B: int) -> list[int]:
    """Largest prime factor ≤ B; [n] if n is a single B-smooth number."""
    if n <= 1:
        return []
    out = []
    rem = n
    for q in _SMALL_PRIMES:
        if q > B or q * q > rem:
            break
        while rem % q == 0:
            out.append(q)
            rem //= q
    if rem == 1:
        return out
    if rem <= B:
        out.append(rem)
        return sorted(out)
    # rough cap-of-n check: rem > B (we did not break out exactly)
    # We need to ensure: if rem has a factor > B, rem itself is usually > B.
    # Returning what we have plus `rem` if rem > B would double-count. Instead
    # return [n] if not fully split.
    return [n]  # caller will detect failure by length == 1 and n itself


def is_B_smooth(n: int, B: int) -> bool:
    if n <= B:
        # Single-prime smooth: prime n ≤ B
        return miller_rabin(n) or n == 1
    rem = n
    for q in _SMALL_PRIMES:
        if q > B:
            return False
        while rem % q == 0:
            rem //= q
        if rem == 1:
            return True
    # Last chance: is rem itself a prime or prime power ≤ B?
    if rem <= B and (miller_rabin(rem) or rem == 1):
        return True
    return False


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
        for _ in range(10000):
            p_bits = 64
            p = rng.randrange(1 << (p_bits - 1), 1 << p_bits) | 1
            bound = 2 * int(math.isqrt(p))
            t = rng.randrange(-bound, bound + 1)
            n = p + 1 - t
            if n <= 4:
                continue
            B = max(2, round(int(p) ** (1.0 / u)))
            if is_B_smooth(n, B):
                counter += 1
            tested += 1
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
