"""Exact factorization certificates for highlighted generated weak fields.

Each entry maps (n,c) to the prime factors and multiplicities of p+1 for
p=2^n-c.  Products are checked by the standard-library regression tests;
python-flint, when present, additionally rechecks every factor's primality.
"""

CERTIFICATES = {
    (137, 33): {
        2: 5, 3: 2, 5: 1, 7: 1, 13: 1, 23: 1, 67: 1, 89: 1,
        397: 1, 683: 1, 2113: 1, 312709: 1, 20857: 1,
        4327489: 1, 599479: 1,
    },
    (218, 257): {
        2: 8, 3: 2, 7: 2, 11: 1, 31: 1, 43: 1, 71: 1, 127: 1,
        151: 1, 211: 1, 281: 1, 331: 1, 337: 1, 5419: 1,
        29191: 1, 152041: 1, 86171: 1, 122921: 1, 106681: 1,
        664441: 1, 1564921: 1,
    },
    (275, 129): {
        2: 7, 3: 1, 5: 1, 269: 1, 7327657: 1, 42875177: 1,
        15152453: 1, 193707721: 1, 761838257287: 1, 2559066073: 1,
        9739278030221: 1, 6713103182899: 1,
    },
    (342, 65): {
        2: 6, 3: 2, 5: 1, 7: 2, 13: 1, 17: 1, 29: 1, 43: 1,
        97: 1, 113: 1, 127: 1, 241: 1, 257: 1, 337: 1, 673: 1,
        1429: 1, 2017: 1, 3361: 1, 5153: 1, 5419: 1, 14449: 1,
        15790321: 1, 88959882481: 1, 25629623713: 1,
        1538595959564161: 1, 54410972897: 1,
    },
    (444, 17): {
        2: 4, 3: 1, 5: 2, 11: 2, 17: 1, 23: 1, 31: 1, 41: 1,
        89: 1, 353: 1, 397: 1, 683: 1, 881: 1, 2113: 1, 2971: 1,
        3191: 1, 61681: 1, 201961: 1, 148721: 1, 109121: 1,
        48912491: 1, 2931542417: 1, 3404676001: 1, 415878438361: 1,
        3630105520141: 1, 11035465708081: 1, 2546717317681681: 1,
    },
    (475, 129): {
        2: 7, 3: 3, 5: 1, 7: 1, 13: 2, 19: 1, 37: 1, 53: 1,
        73: 1, 79: 1, 109: 1, 157: 1, 313: 1, 937: 1, 1249: 1,
        1613: 1, 2731: 1, 3121: 1, 6553: 1, 7489: 1, 8191: 1,
        21061: 1, 21841: 1, 348661: 1, 86113: 1, 121369: 1,
        22366891: 1, 7830118297: 1, 1112388285061: 1,
        370244405487013669: 1, 5302306226370307681801: 1,
    },
}

EXPECTED_LOG_WORK = {
    (137, 33): 11.8500,
    (218, 257): 11.8943,
    (275, 129): 22.6676,
    (342, 65): 25.2506,
    (444, 17): 25.7507,
    (475, 129): 36.0956,
}


import math

from _native_accel import BIG_MAX, NATIVE


def lucas_v_mod(P: int, k: int, n: int) -> int:
    """Compute Lucas V_k(P, 1) mod n via binary Montgomery ladder in O(log k) mulmods."""
    if k < 0:
        raise ValueError("k must be non-negative")
    if k == 0:
        return 2 % n
    P %= n
    if k == 1:
        return P
    if NATIVE is not None and (n & 1) and 1 < n <= BIG_MAX and k <= BIG_MAX:
        return NATIVE.lucas_v_mod_big(P, k, n)
    v0 = P
    v1 = (P * P - 2) % n
    for bit in range(k.bit_length() - 2, -1, -1):
        if (k >> bit) & 1:
            v0 = (v0 * v1 - P) % n
            v1 = (v1 * v1 - 2) % n
        else:
            v1 = (v0 * v1 - P) % n
            v0 = (v0 * v0 - 2) % n
    return v0


def _jacobi_odd(a: int, n: int) -> int:
    a %= n
    res = 1
    while a:
        if not (a & 1):
            tz = (a & -a).bit_length() - 1
            a >>= tz
            if (tz & 1) and ((n & 7) in (3, 5)):
                res = -res
        a, n = n, a
        if (a & 3) == 3 and (n & 3) == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def _lucas_cofactor_tree(seed: int, items: list[tuple[int, int, int]], p: int, out: list[int]) -> None:
    """Evaluate V_{(p+1)/q_i^{e_i}}(seed, 1) mod p at all leaves via composition tree."""
    m = len(items)
    if m == 1:
        out.append(seed)
        return
    mid = m >> 1
    left = items[:mid]
    right = items[mid:]
    prod_left = 1
    for _, _, qe in left:
        prod_left *= qe
    prod_right = 1
    for _, _, qe in right:
        prod_right *= qe
    _lucas_cofactor_tree(lucas_v_mod(seed, prod_right, p), left, p, out)
    _lucas_cofactor_tree(lucas_v_mod(seed, prod_left, p), right, p, out)


def verify_pplus1_lucas_certificate(
    p: int, factors: dict[int, int] | list[tuple[int, int]]
) -> bool:
    """Deterministic Brillhart-Lehmer-Selfridge (N+1) Lucas primality proof for p.

    Requires the complete prime factorization of p + 1. Uses a fixed quadratic
    discriminant D0 with (D0/p) = -1 and Cayley-parametrized norm-1 torus traces
    P_c = 2*(c^2 + D0)/(c^2 - D0) mod p (all sharing squarefree discriminant D0)
    together with a Lucas-V composition remainder tree and batched cofactor GCD.
    """
    if p < 2:
        return False
    if p in (2, 3):
        return True
    if not (p & 1):
        return False
    items_raw = list(factors.items()) if isinstance(factors, dict) else list(factors)
    if not items_raw:
        return False
    if (
        NATIVE is not None
        and p <= BIG_MAX
        and (p + 1) <= BIG_MAX
        and all(0 <= q <= BIG_MAX and 0 <= e < (1 << 32) for q, e in items_raw)
    ):
        return NATIVE.verify_pplus1_lucas_big(p, items_raw)
    items: list[tuple[int, int, int]] = []
    product = 1
    for q, e in items_raw:
        if q < 2 or e < 1:
            return False
        qe = q**e
        items.append((q, e, qe))
        product *= qe
    if product != p + 1:
        return False

    # Choose fixed D0 = P0^2 - 4 with Jacobi(D0, p) == -1.
    P0 = 3
    while True:
        D0 = P0 * P0 - 4
        j = _jacobi_odd(D0, p)
        if j == -1:
            break
        if j == 0 and math.gcd(D0, p) < p:
            return False
        P0 += 1

    base_seeds: list[int] = []
    _lucas_cofactor_tree(P0, items, p, base_seeds)
    # Check V_{p+1}(P0, 1) == 2 mod p via leaf 0 and collect cofactor witnesses W_i = V_{(p+1)/q_i}.
    uncertified: list[int] = []
    acc = 1
    for idx, ((q, e, _qe), s_val) in enumerate(zip(items, base_seeds)):
        w = lucas_v_mod(s_val, q ** (e - 1), p) if e > 1 else s_val
        if idx == 0:
            if lucas_v_mod(w, q, p) != 2:
                return False
        diff = (w - 2) % p
        if diff == 0:
            uncertified.append(q)
        else:
            acc = (acc * diff) % p
    if math.gcd(acc, p) != 1:
        return False
    if not uncertified:
        return True

    # Certify any remaining prime divisors q | (p+1) inside the SAME torus T_2(F_p, D0)
    # via Cayley trace P_c = 2*(c^2 + D0) * (c^2 - D0)^{-1} mod p (discriminant = square * D0).
    for q in uncertified:
        cof = (p + 1) // q
        certified_q = False
        for c in range(2, 256):
            c2 = c * c
            denom = (c2 - D0) % p
            if denom == 0 or (c % p) == 0:
                continue
            g_d = math.gcd(denom, p)
            if g_d != 1:
                return False
            Pc = (2 * (c2 + D0) * pow(denom, -1, p)) % p
            w = lucas_v_mod(Pc, cof, p)
            if lucas_v_mod(w, q, p) != 2:
                return False
            diff = (w - 2) % p
            if diff != 0:
                if math.gcd(diff, p) != 1:
                    return False
                certified_q = True
                break
        if not certified_q:
            return False
    return True
