#!/usr/bin/env python3
"""Complete Pohlig--Hellman control on the generated 218-bit weak curve.

The curve is y^2=x^3+x over F_p with p=2^218-257.  Since p=3 mod 4, this
j=1728 curve has p+1 points.  The complete order factors into 21 prime-power
components.  The planted secret is recovered by projection, BSGS, and CRT.
"""

import math

from _native_accel import BIG_MAX, NATIVE, U64_MAX


P218 = 2**218 - 257
ORDER218 = P218 + 1
FACTORS218 = {
    2: 8, 3: 2, 7: 2, 11: 1, 31: 1, 43: 1, 71: 1, 127: 1, 151: 1,
    211: 1, 281: 1, 331: 1, 337: 1, 5419: 1, 29191: 1, 152041: 1,
    86171: 1, 122921: 1, 106681: 1, 664441: 1, 1564921: 1,
}


def add(P, Q, p, a=1):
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


def _jac_double_py(P, p, a):
    if P is None:
        return None
    X1, Y1, Z1 = P
    if Y1 == 0:
        return None
    Y1_sq = (Y1 * Y1) % p
    S = (4 * X1 * Y1_sq) % p
    Z1_sq = (Z1 * Z1) % p
    M = (3 * X1 * X1 + a * Z1_sq * Z1_sq) % p
    X3 = (M * M - 2 * S) % p
    Y3 = (M * (S - X3) - 8 * Y1_sq * Y1_sq) % p
    Z3 = (2 * Y1 * Z1) % p
    return (X3, Y3, Z3)


def _jac_add_py(P, Q, p, a):
    if P is None:
        return Q
    if Q is None:
        return P
    X1, Y1, Z1 = P
    X2, Y2, Z2 = Q
    Z1_sq = (Z1 * Z1) % p
    Z2_sq = (Z2 * Z2) % p
    U1 = (X1 * Z2_sq) % p
    U2 = (X2 * Z1_sq) % p
    S1 = (Y1 * Z2 * Z2_sq) % p
    S2 = (Y2 * Z1 * Z1_sq) % p
    if U1 == U2:
        if S1 == S2:
            return _jac_double_py(P, p, a)
        return None
    H = (U2 - U1) % p
    two_H = (2 * H) % p
    I = (two_H * two_H) % p
    J = (H * I) % p
    r = (2 * (S2 - S1)) % p
    V = (U1 * I) % p
    X3 = (r * r - J - 2 * V) % p
    Y3 = (r * (V - X3) - 2 * S1 * J) % p
    Z3 = (((Z1 + Z2) * (Z1 + Z2) - Z1_sq - Z2_sq) * H) % p
    return (X3, Y3, Z3)


def _jac_to_affine_py(P, p):
    if P is None:
        return None
    X, Y, Z = P
    zi = pow(Z, -1, p)
    zi2 = (zi * zi) % p
    return ((X * zi2) % p, (Y * zi2 * zi) % p)


def multiply(k, P, p, a=1):
    if P is None or k == 0:
        return None
    if k < 0:
        P = (P[0], (-P[1]) % p)
        k = -k
    if NATIVE is not None and (p & 1) and p <= BIG_MAX and k <= BIG_MAX:
        return NATIVE.ec_mul_big(k, P, p, a)
    cur = (P[0] % p, P[1] % p, 1)
    acc = None
    while k:
        if k & 1:
            acc = _jac_add_py(acc, cur, p, a)
        k >>= 1
        if k:
            cur = _jac_double_py(cur, p, a)
    return _jac_to_affine_py(acc, p)


def curve_point(x, p, a=1, b=0):
    """Find an affine point for p=3 mod 4, or return None."""
    rhs = (x**3 + a * x + b) % p
    y = pow(rhs, (p + 1) // 4, p)
    return (x, y) if y * y % p == rhs else None


def point_order(P, group_order, factors, p):
    if P is None:
        return 1
    if (
        NATIVE is not None
        and (p & 1)
        and p <= BIG_MAX
        and all(q**e <= U64_MAX for q, e in factors.items())
    ):
        if NATIVE.ec_has_full_order_big(P, list(factors.items()), p, 1):
            return group_order
    order = group_order
    for q, exponent in factors.items():
        for _ in range(exponent):
            if multiply(order // q, P, p) is None:
                order //= q
            else:
                break
    return order


def bsgs(P, Q, order, p):
    """Solve Q=[x]P for 0 <= x < order."""
    if (
        NATIVE is not None
        and (p & 1)
        and p <= BIG_MAX
        and 0 < order <= U64_MAX
    ):
        return NATIVE.ec_bsgs_big(P, Q, order, p, 1)
    m = math.isqrt(order) + 1
    baby = {}
    current = None
    for j in range(m):
        baby[current] = j
        current = add(current, P, p)
    step = multiply(m, P, p)
    negative_step = (step[0], -step[1] % p) if step else None
    current = Q
    for i in range(m + 1):
        if current in baby:
            candidate = i * m + baby[current]
            if candidate < order and multiply(candidate, P, p) == Q:
                return candidate
        current = add(current, negative_step, p)
    raise ValueError("BSGS did not find a logarithm")


def pohlig_hellman(G, Q, group_order, factors, p):
    items = list(factors.items())
    moduli = [q**exponent for q, exponent in items]
    if (
        NATIVE is not None
        and G is not None
        and Q is not None
        and (p & 1)
        and p <= BIG_MAX
        and all(m <= U64_MAX for m in moduli)
    ):
        res_vals, baby_slots = NATIVE.ec_pohlig_hellman_residues_big(G, Q, moduli, p, 1)
        residues = list(zip(res_vals, moduli))
    else:
        residues = []
        baby_slots = 0
        for modulus in moduli:
            cofactor = group_order // modulus
            projected_G = multiply(cofactor, G, p)
            projected_Q = multiply(cofactor, Q, p)
            residue = bsgs(projected_G, projected_Q, modulus, p)
            residues.append((residue, modulus))
            baby_slots += math.isqrt(modulus) + 1

    x = 0
    modulus = 1
    for residue, prime_power in residues:
        x += modulus * ((residue - x) * pow(modulus % prime_power, -1, prime_power) % prime_power)
        modulus *= prime_power
    assert modulus == group_order
    return x, baby_slots


def recover_planted_secret(secret=123456789012345678901234567890):
    product = 1
    for q, exponent in FACTORS218.items():
        product *= q**exponent
    assert product == ORDER218

    generator = None
    for x in range(1, 10000):
        candidate = curve_point(x, P218)
        if candidate is not None and point_order(candidate, ORDER218, FACTORS218, P218) == ORDER218:
            generator = candidate
            break
    if generator is None:
        raise RuntimeError("no full-order generator found")
    target = multiply(secret, generator, P218)
    recovered, baby_slots = pohlig_hellman(generator, target, ORDER218, FACTORS218, P218)
    assert recovered == secret
    assert multiply(recovered, generator, P218) == target
    return generator, recovered, baby_slots


def main():
    generator, recovered, baby_slots = recover_planted_secret()
    print(f"generator: {generator}")
    print(f"recovered: {recovered}")
    print(f"21 prime-power components; {baby_slots} baby-table slots")


if __name__ == "__main__":
    main()
