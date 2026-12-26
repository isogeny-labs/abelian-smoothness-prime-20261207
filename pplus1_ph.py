#!/usr/bin/env python3
"""Complete Pohlig--Hellman control on the generated 218-bit weak curve.

The curve is y^2=x^3+x over F_p with p=2^218-257.  Since p=3 mod 4, this
j=1728 curve has p+1 points.  The complete order factors into 21 prime-power
components.  The planted secret is recovered by projection, BSGS, and CRT.
"""

import math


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


def multiply(k, P, p, a=1):
    result = None
    while k:
        if k & 1:
            result = add(result, P, p, a)
        P = add(P, P, p, a)
        k >>= 1
    return result


def curve_point(x, p, a=1, b=0):
    """Find an affine point for p=3 mod 4, or return None."""
    rhs = (x**3 + a * x + b) % p
    y = pow(rhs, (p + 1) // 4, p)
    return (x, y) if y * y % p == rhs else None


def point_order(P, group_order, factors, p):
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
    residues = []
    baby_slots = 0
    for q, exponent in factors.items():
        modulus = q**exponent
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
