#!/usr/bin/env python3
"""Special-p+1 weak-curve scanner.

Algebraic detection and CM model selection use only the standard library.
Exact integer factorization uses the optional ``python-flint`` package:

    python3 -m pip install python-flint

The scanner produces alternative weak curves over selected fields.  It does
not claim an attack on standardized curves with nonzero trace.
"""

from __future__ import annotations

import argparse
import math

from _native_accel import BIG_MAX, NATIVE, U64_MAX

try:
    import flint
except ImportError:  # Optional; algebraic and CM checks remain available.
    flint = None


NAMED_FIELDS = (
    ("P-192", 2**192 - 2**64 - 1),
    ("P-224", 2**224 - 2**96 + 1),
    ("P-256", 2**256 - 2**224 + 2**192 + 2**96 - 1),
    ("P-384", 2**384 - 2**128 - 2**96 + 2**32 - 1),
    ("P-521", 2**521 - 1),
    ("secp256k1", 2**256 - 2**32 - 977),
    ("Curve25519", 2**255 - 19),
    ("Ed448", 2**448 - 2**224 - 1),
    ("Curve1174 field", 2**251 - 9),
    ("Curve41417 field", 2**414 - 17),
)

# Class-number-one imaginary quadratic discriminants and their singular j-invariants.
CM_MODELS = (
    (-4, 1728),
    (-3, 0),
    (-8, 8000),
    (-7, -3375),
    (-11, -32768),
    (-19, -884736),
    (-43, -884736000),
    (-67, -147197952000),
    (-163, -262537412640768000),
)

DEFERRED_CASES = (
    (291, 19), (292, 197), (320, 197), (326, 101), (329, 243),
    (346, 197), (357, 243), (374, 65), (379, 19), (379, 99),
    (380, 65), (389, 51), (414, 17), (415, 55), (422, 101),
    (428, 65), (431, 201), (440, 33), (452, 3), (468, 17),
    (488, 17), (492, 129),
)


def divisors(n):
    small = []
    large = []
    for d in range(1, math.isqrt(n) + 1):
        if n % d == 0:
            small.append(d)
            if d * d != n:
                large.append(n // d)
    return small + large[::-1]


def mobius(n):
    if n == 1:
        return 1
    exponent = 0
    d = 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            exponent += 1
            if n % d == 0:
                return 0
        d += 1 if d == 2 else 2
    if n > 1:
        exponent += 1
    return -1 if exponent % 2 else 1


def cyclotomic_homogeneous(n, x, y):
    """Return Phi_n(x,y) using exact integer arithmetic."""
    numerator = 1
    denominator = 1
    is_mersenne = x == 2 and y == 1
    for d in divisors(n):
        mu = mobius(n // d)
        if mu == 0:
            continue
        term = ((1 << d) - 1) if is_mersenne else (x**d - y**d)
        if mu == 1:
            numerator *= term
        else:
            denominator *= term
    assert numerator % denominator == 0
    return numerator // denominator


def integer_nth_root(value, exponent):
    if value <= 1:
        return value if value >= 0 else None
    if exponent == 1:
        return value
    if exponent == 2:
        r = math.isqrt(value)
        return r if r * r == value else None
    em1 = exponent - 1
    x = 1 << ((value.bit_length() + em1) // exponent)
    while True:
        x_pow = x**em1
        nx = (em1 * x + value // x_pow) // exponent
        if nx >= x:
            break
        x = nx
    return x if x**exponent == value else None


def algebraic_form(n, c):
    """Detect an algebraic factorization of p+1 for p=2^n-c.

    Returns ``(label, components)`` whose components multiply to p+1, or
    ``None`` when the requested Cunningham/perfect-power forms do not apply.
    """
    if c == 1:
        return f"2^{n}", [2**n]
    z = c - 1
    e = (z & -z).bit_length() - 1
    d = z >> e
    exponent = n - e
    if d == 1:
        components = [2**e] + [cyclotomic_homogeneous(k, 2, 1) for k in divisors(exponent)]
        return f"2^{e}(2^{exponent}-1)", components

    selected = None
    for power in range(d.bit_length() - 1, 1, -1):
        if exponent % power:
            continue
        base = integer_nth_root(d, power)
        if base is not None:
            selected = base, power
            break
    if selected is None:
        return None
    base, power = selected
    A = 2 ** (exponent // power)
    components = [2**e] + [cyclotomic_homogeneous(k, A, base) for k in divisors(power)]
    label = f"2^{e}(A^{power}-{base}^{power}), A=2^{exponent // power}"
    return label, components


def kronecker(a, n):
    """Kronecker symbol (a/n) for positive odd n, without dependencies."""
    if n <= 0 or not (n & 1):
        raise ValueError("n must be positive and odd")
    a %= n
    if a == 0:
        return int(n == 1)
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


# Quadratic non-residues modulo |D| for prime |D| == 3 (mod 4):
# by quadratic reciprocity, (-|D| / p) == (p mod |D| / |D|) for odd prime p > |D|.
_CM_QNR_TABLE = {
    abs_d: frozenset(range(1, abs_d)) - {x * x % abs_d for x in range(1, abs_d)}
    for abs_d in (3, 7, 11, 19, 43, 67, 163)
}


def _cm_is_inert(discriminant, p):
    if discriminant == -4:
        return (p & 3) == 3
    if discriminant == -8:
        return (p & 7) in (5, 7)
    abs_d = -discriminant
    return (p % abs_d) in _CM_QNR_TABLE[abs_d]


def j_invariant(a, b, p):
    a_m = a % p
    a3 = a_m * a_m % p * a_m % p
    b_m = b % p
    denom = (4 * a3 + 27 * (b_m * b_m % p)) % p
    return 6912 * a3 % p * pow(denom, -1, p) % p


def cm_trace_zero_model(p):
    """Find a class-number-one CM model inert at p, hence trace zero for p>3."""
    for discriminant, j in CM_MODELS:
        if p <= abs(discriminant) or not _cm_is_inert(discriminant, p):
            continue
        if j == 0:
            a, b = 0, 1
        elif j == 1728:
            a, b = 1, 0
        elif j == 8000:
            a, b = -4320, 96768
        elif j == -32768:
            a, b = -264, 1694
        else:
            denominator = pow((1728 - j) % p, -1, p)
            a = 3 * j * denominator % p
            b = 2 * j * denominator % p
        a_mod = a % p
        b_mod = b % p
        a3 = a_mod * a_mod % p * a_mod % p
        disc = (4 * a3 + 27 * (b_mod * b_mod % p)) % p
        assert disc != 0
        assert 6912 * a3 % p * pow(disc, -1, p) % p == j % p
        return discriminant, j, a_mod, b_mod
    return None


_SCAN_PRIMES_16 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)
_SCAN_WHEEL_53 = math.prod(_SCAN_PRIMES_16[1:])
_SINCLAIR_U64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def probable_prime(n, witnesses=16):
    """Miller--Rabin used only when python-flint is unavailable."""
    if n < 2:
        return False
    if not (n & 1):
        return n == 2
    if NATIVE is not None:
        if n <= U64_MAX and witnesses >= 7:
            return NATIVE.is_prime_u64(n)
        if n <= BIG_MAX:
            return NATIVE.miller_rabin_big(n, witnesses)
    if n <= 53:
        return n in _SCAN_PRIMES_16
    if math.gcd(n, _SCAN_WHEEL_53) != 1:
        return False
    if n < 59 * 59:
        return True
    nm1 = n - 1
    s = (nm1 & -nm1).bit_length() - 1
    d = nm1 >> s
    if n < (1 << 64) and witnesses >= 7:
        bases = _SINCLAIR_U64
    else:
        bases = _SCAN_PRIMES_16[:witnesses]
    for base in bases:
        if base >= nm1:
            base %= n
            if base == 0:
                continue
        x = pow(base, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def is_prime(n):
    return bool(flint.fmpz(n).is_prime()) if flint is not None else probable_prime(n)


def factor_integer(n):
    if flint is None:
        raise RuntimeError("exact factorization requires the optional python-flint package")
    factors = [(int(q), int(e)) for q, e in flint.fmpz(n).factor()]
    product = 1
    for q, exponent in factors:
        assert flint.fmpz(q).is_prime()
        product *= q**exponent
    assert product == n
    return factors


def ph_summary(factors):
    work = sum(exponent * math.sqrt(q) for q, exponent in factors)
    largest = max(q for q, _ in factors)
    return largest, work, math.log2(work)


def scan_case(n, c, factor=True):
    p = 2**n - c
    if not is_prime(p):
        return None
    detected = algebraic_form(n, c)
    if detected is None:
        return None
    label, components = detected
    product = 1
    for component in components:
        product *= component
    assert product == p + 1
    result = {"n": n, "c": c, "p": p, "form": label, "cm": cm_trace_zero_model(p)}
    if factor:
        factors = factor_integer(p + 1)
        largest, work, log_work = ph_summary(factors)
        result.update(factors=factors, largest=largest, work=work, log_work=log_work)
    return result


def print_result(result):
    cm = result["cm"]
    line = f"n={result['n']} c={result['c']} {result['form']} CM_D={cm[0] if cm else '?'}"
    if "log_work" in result:
        line += f" qmax={result['largest']} PH=2^{result['log_work']:.4f}"
    print(line, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--named", action="store_true", help="scan the named-field registry")
    parser.add_argument("--deferred", action="store_true", help="scan the previously deferred cases")
    parser.add_argument("--sweep", nargs=2, type=int, metavar=("START", "STOP"))
    parser.add_argument("--cmax", type=int, default=255)
    parser.add_argument("--case", nargs=2, type=int, action="append", metavar=("N", "C"))
    parser.add_argument("--no-factor", action="store_true", help="detect algebraic forms only")
    args = parser.parse_args()

    cases = []
    if args.case:
        cases.extend(tuple(case) for case in args.case)
    if args.deferred:
        cases.extend(DEFERRED_CASES)
    if args.sweep:
        start, stop = args.sweep
        cases.extend((n, c) for n in range(start, stop + 1) for c in range(1, args.cmax + 1, 2))
    for n, c in cases:
        result = scan_case(n, c, factor=not args.no_factor)
        if result is not None:
            print_result(result)

    if args.named or not (cases or args.deferred):
        for name, p in NAMED_FIELDS:
            cm = cm_trace_zero_model(p)
            assert cm is not None
            if args.no_factor:
                print(f"{name}: CM_D={cm[0]} j={cm[1]}")
                continue
            factors = factor_integer(p + 1)
            largest, work, log_work = ph_summary(factors)
            print(f"{name}: CM_D={cm[0]} j={cm[1]} qmax={largest} PH=2^{log_work:.4f}")


if __name__ == "__main__":
    main()
