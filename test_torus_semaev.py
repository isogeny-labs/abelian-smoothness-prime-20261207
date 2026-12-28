"""Regression tests for direct cyclotomic symmetry in Chebyshev--Semaev systems.

The cyclotomic analogues are N=17=Phi_4(4), N=73=Phi_3(8), and
N=43 | Phi_7(4) with ord_43(4)=7.  The matched generic control uses the same
field and curve as the k=4 case, but N=19 and ord_19(4)=9.

For eight targets per system, the test checks genuine finite common-root S_4
relation triples and actual decompositions into three signed factor-base curve
points.  A failing image either leaves the factor base or fails the target S_4
relation.  Polynomial-GCD checks exclude degenerate resultant-only branches.

The counterexamples rule out direct coordinatewise sigma-closure in these
systems.  They do not rule out a special compatible endomorphism or a
redesigned, explicitly equivariant relation construction.
"""

from dataclasses import dataclass
import unittest

from _native_accel import NATIVE, U64_MAX


def square_table(p):
    table = {0: [0]}
    for y in range(1, (p - 1) // 2 + 1):
        sq = (y * y) % p
        table.setdefault(sq, []).extend((y, p - y))
    if not (p & 1) and p > 1:
        half = p // 2
        table.setdefault((half * half) % p, []).append(half)
    return table


def curve_points(p, a, b, squares=None):
    squares = squares or square_table(p)
    points = []
    x_coordinates = set()
    for x in range(p):
        ys = squares.get((x**3 + a * x + b) % p, [])
        if ys:
            x_coordinates.add(x)
            points.extend((x, y) for y in ys)
    return points, x_coordinates


def add(P, Q, p, a):
    """Short-Weierstrass addition, with None as the point at infinity."""
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        if y1 == 0:
            return None
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def chebyshev_table(n, p):
    """Return [C_n(u) mod p for u in F_p] via binary Chebyshev/Lucas ladder."""
    if n == 0:
        return [1 % p] * p
    if n == 1:
        return list(range(p))
    if NATIVE is not None and 0 <= n <= U64_MAX and 0 < p < (1 << 32):
        return NATIVE.chebyshev_table(n, p)
    out = [0] * p
    half = p // 2
    odd_n = bool(n & 1)
    top_bit = n.bit_length() - 2
    for u in range(half + 1):
        v0 = u
        v1 = (2 * u * u - 1) % p
        for bit in range(top_bit, -1, -1):
            if (n >> bit) & 1:
                v0, v1 = (2 * v0 * v1 - u) % p, (2 * v1 * v1 - 1) % p
            else:
                v0, v1 = (2 * v0 * v0 - 1) % p, (2 * v0 * v1 - u) % p
        out[u] = v0
        if u > 0:
            out[p - u] = (p - v0) if (odd_n and v0 != 0) else v0
    return out


def multiplicative_order(a, n):
    value = a % n
    exponent = 1
    while value != 1:
        value = value * a % n
        exponent += 1
    return exponent


def s3_quadratic(x1, x2, p, a, b):
    """Coefficients of S_3(x1,x2,X) for y^2=x^3+a*x+b."""
    s = (x1 + x2) % p
    c = x1 * x2 % p
    return (
        (s * s - 4 * c) % p,
        (-2 * s * (c + a) - 4 * b) % p,
        ((c - a) ** 2 - 4 * s * b) % p,
    )


def resultant2(f, g, p):
    """Sylvester resultant of two quadratics."""
    a2, a1, a0 = f
    b2, b1, b0 = g
    return (
        a0 * a0 * b2 * b2
        - a0 * a1 * b1 * b2
        - 2 * a0 * a2 * b0 * b2
        + a0 * a2 * b1 * b1
        + a1 * a1 * b0 * b2
        - a1 * a2 * b0 * b1
        + a2 * a2 * b0 * b0
    ) % p


def common_root(f, g, p):
    """Whether two small polynomials have a common algebraic-closure root."""
    def normalize(poly):
        poly = [coefficient % p for coefficient in poly]
        while poly and poly[0] == 0:
            poly.pop(0)
        return poly

    def remainder(dividend, divisor):
        dividend = normalize(dividend)
        while dividend and len(dividend) >= len(divisor):
            scale = dividend[0] * pow(divisor[0], -1, p) % p
            for i, coefficient in enumerate(divisor):
                dividend[i] = (dividend[i] - scale * coefficient) % p
            dividend = normalize(dividend)
        return dividend

    f = normalize(f)
    g = normalize(g)
    if not f or not g:
        return False
    while g:
        f, g = g, remainder(f, g)
    return len(f) > 1


def s4_zero(x1, x2, x3, target_x, p, a, b):
    f = s3_quadratic(x1, x2, p, a, b)
    g = s3_quadratic(x3, target_x, p, a, b)
    return resultant2(f, g, p) == 0


@dataclass(frozen=True)
class Expected:
    group_order: int
    factor_base_size: int
    actual: int
    actual_bad: int
    regular: int
    regular_bad: int


@dataclass(frozen=True)
class Case:
    label: str
    p: int
    n: int
    x: int
    order: int
    expected: Expected


CASES = (
    Case("cyclotomic k=4", 1291, 17, 4, 4, Expected(1287, 6, 62, 62, 64, 64)),
    Case("generic control", 1291, 19, 4, 9, Expected(1287, 5, 36, 36, 36, 36)),
    Case("cyclotomic k=3", 1021, 73, 8, 3, Expected(1042, 14, 236, 210, 302, 156)),
    Case("cyclotomic k=7", 257, 43, 4, 7, Expected(249, 11, 362, 362, 362, 362)),
)


def run_case(case, points, x_coordinates):
    p, n, x, a, b = case.p, case.n, case.x, 1, 1
    assert len(points) + 1 == case.expected.group_order
    assert multiplicative_order(x, n) == case.order

    if NATIVE is not None and p < (1 << 32):
        res = NATIVE.torus_semaev_case(p, n, x)
        (
            grp_order,
            fb_size,
            actual,
            actual_bad,
            regular,
            regular_bad,
            has_w,
            wt_x,
            wt_y,
            wu,
            wv,
            ww,
            msu,
            msv,
            msw,
            mres,
        ) = res
        assert grp_order == case.expected.group_order
        assert fb_size == case.expected.factor_base_size
        observed = (actual, actual_bad, regular, regular_bad)
        expected = (
            case.expected.actual,
            case.expected.actual_bad,
            case.expected.regular,
            case.expected.regular_bad,
        )
        assert observed == expected, (case.label, observed, expected)
        assert regular_bad > 0 and actual_bad > 0
        return (
            ((wt_x, wt_y), (wu, wv, ww), (msu, msv, msw), mres) if has_w else None
        )

    membership = chebyshev_table(n, p)
    sigma = chebyshev_table(x, p)
    torus = [u for u in range(p) if membership[u] == 1]
    factor_base_set = {u for u in torus if u in x_coordinates}
    assert len(factor_base_set) == case.expected.factor_base_size
    assert len({sigma[u] for u in torus}) == len(torus)

    # Precompute O(p) modular inverse and square root tables for F_p[Z] indexing
    inv = [0] * p
    inv[1] = 1
    for i in range(2, p):
        inv[i] = (p - (p // i)) * inv[p % i] % p
    squares = square_table(p)

    def classify_quad(q):
        a2, a1, a0 = q
        if a2 == 0:
            if a1 == 0:
                return ("zero", ()) if a0 == 0 else ("const", ())
            return ("roots", (((p - a0) * inv[a1]) % p,))
        disc = (a1 * a1 - 4 * a2 * a0) % p
        sqrts = squares.get(disc)
        if not sqrts:
            ia2 = inv[a2]
            return ("irred", ((a1 * ia2) % p, (a0 * ia2) % p))
        i2a2 = inv[(2 * a2) % p]
        r1 = ((-a1 + sqrts[0]) * i2a2) % p
        if len(sqrts) == 1:
            return ("roots", (r1,))
        r2 = ((-a1 + sqrts[1]) * i2a2) % p
        return ("roots", (r1,) if r1 == r2 else (min(r1, r2), max(r1, r2)))

    pair_coefficients = {}
    pairs_by_root = [[] for _ in range(p)]
    pairs_by_irred = {}
    for u in torus:
        for v in torus:
            f = s3_quadratic(u, v, p, a, b)
            pair_coefficients[u, v] = f
            kind, payload = classify_quad(f)
            if kind == "roots":
                for r in payload:
                    pairs_by_root[r].append((u, v))
            elif kind == "irred":
                pairs_by_irred.setdefault(payload, []).append((u, v))

    factor_points = [point for point in points if point[0] in factor_base_set]
    relations = {}
    for P in factor_points:
        for Q in factor_points:
            PQ = add(P, Q, p, a)
            for S in factor_points:
                R = add(PQ, S, p, a)
                if R is not None:
                    relations.setdefault(R, set()).add((P[0], Q[0], S[0]))

    targets = sorted(relations)[:8]
    assert len(targets) == 8
    actual = sum(len(relations[target]) for target in targets)
    actual_bad = 0
    regular = regular_bad = 0
    first_counterexample = None

    for target in targets:
        target_x = target[0]
        for triple in relations[target]:
            image = tuple(sigma[u] for u in triple)
            bad = any(u not in factor_base_set for u in image)
            if not bad:
                f = pair_coefficients[image[0], image[1]]
                g = s3_quadratic(image[2], target_x, p, a, b)
                bad = resultant2(f, g, p) != 0 or not common_root(f, g, p)
            actual_bad += bad

        matched = set()
        for w in torus:
            g = s3_quadratic(w, target_x, p, a, b)
            kind, payload = classify_quad(g)
            if kind == "roots":
                for r in payload:
                    for u, v in pairs_by_root[r]:
                        matched.add((u, v, w))
            elif kind == "irred":
                for u, v in pairs_by_irred.get(payload, ()):
                    matched.add((u, v, w))

        for u, v, w in sorted(matched):
            regular += 1
            mapped_f = pair_coefficients[sigma[u], sigma[v]]
            mapped_g = s3_quadratic(sigma[w], target_x, p, a, b)
            mapped_resultant = resultant2(mapped_f, mapped_g, p)
            bad = mapped_resultant != 0 or not common_root(mapped_f, mapped_g, p)
            regular_bad += bad
            if bad and first_counterexample is None:
                first_counterexample = (
                    target,
                    (u, v, w),
                    (sigma[u], sigma[v], sigma[w]),
                    mapped_resultant,
                )

    observed = (actual, actual_bad, regular, regular_bad)
    expected = (
        case.expected.actual,
        case.expected.actual_bad,
        case.expected.regular,
        case.expected.regular_bad,
    )
    assert observed == expected, (case.label, observed, expected)
    assert regular_bad > 0 and actual_bad > 0
    return first_counterexample


class TorusSemaevNonclosureTest(unittest.TestCase):
    def test_summation_polynomials_against_direct_addition(self):
        p, a, b = 101, 2, 3
        points, _ = curve_points(p, a, b)
        s3_checks = s4_checks = 0
        for P in points:
            for Q in points:
                R = add(P, Q, p, a)
                if R is None:
                    continue
                x1, x2, x3 = P[0], Q[0], R[0]
                s = (x1 + x2 + x3) % p
                e2 = (x1 * x2 + x1 * x3 + x2 * x3) % p
                e3 = x1 * x2 * x3 % p
                self.assertEqual(((e2 - a) ** 2 - 4 * s * (e3 + b)) % p, 0)
                s3_checks += 1
        for P in points[:12]:
            for Q in points[:12]:
                PQ = add(P, Q, p, a)
                for S in points[:12]:
                    R = add(PQ, S, p, a)
                    if R is not None:
                        self.assertTrue(s4_zero(P[0], Q[0], S[0], R[0], p, a, b))
                        s4_checks += 1
        self.assertEqual((s3_checks, s4_checks), (8930, 1704))

    def test_explicit_actual_relation(self):
        p, a, b = 1291, 1, 1
        points, x_coordinates = curve_points(p, a, b)
        P, Q, S = (50, 1013), (233, 640), (1161, 1253)
        target = (4, 533)
        self.assertTrue(all(point in points for point in (P, Q, S, target)))
        self.assertEqual(add(P, Q, p, a), (358, 934))
        self.assertEqual(add(add(P, Q, p, a), S, p, a), target)
        sigma = chebyshev_table(4, p)
        mapped = tuple(sigma[u] for u in (P[0], Q[0], S[0]))
        self.assertEqual(mapped, (227, 520, 133))
        self.assertNotIn(227, x_coordinates)
        original_resultant = resultant2(
            s3_quadratic(50, 233, p, a, b), s3_quadratic(1161, 4, p, a, b), p
        )
        mapped_resultant = resultant2(
            s3_quadratic(227, 520, p, a, b), s3_quadratic(133, 4, p, a, b), p
        )
        self.assertEqual(original_resultant, 0)
        self.assertEqual(mapped_resultant, 375)

    def test_cyclotomic_cases_and_generic_control(self):
        for case in CASES:
            with self.subTest(case=case.label):
                squares = square_table(case.p)
                points, x_coordinates = curve_points(case.p, 1, 1, squares)
                witness = run_case(case, points, x_coordinates)
                self.assertIsNotNone(witness)

    def test_chebyshev_ladder_and_rust_python_equivalence(self):
        p = 257
        for n in (0, 1, 2, 3, 4, 17, 43, 73):
            if n == 0:
                ref = [1] * p
            else:
                prev, cur = [1] * p, list(range(p))
                for _ in range(2, n + 1):
                    prev, cur = cur, [
                        (2 * u * c - pr) % p for u, pr, c in zip(range(p), prev, cur)
                    ]
                ref = cur
            self.assertEqual(chebyshev_table(n, p), ref)

        global NATIVE
        saved = NATIVE
        if saved is None:
            return
        try:
            for case in CASES:
                squares = square_table(case.p)
                points, x_coords = curve_points(case.p, 1, 1, squares)
                NATIVE = saved
                w_rust = run_case(case, points, x_coords)
                NATIVE = None
                w_py = run_case(case, points, x_coords)
                self.assertEqual(w_rust, w_py)
        finally:
            NATIVE = saved


if __name__ == "__main__":
    unittest.main()
