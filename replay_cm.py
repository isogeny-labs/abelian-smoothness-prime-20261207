"""Independent toy integer smoothness replay and matched-window experiment."""

import csv
import math
import random
from collections import Counter
from pathlib import Path

from scipy.stats import binomtest
from sympy import factorint, isprime

from cm_smoothness import is_B_smooth

Dvals = [
    3,
    4,
    7,
    8,
    11,
    19,
    43,
    67,
    163,
    15,
    20,
    24,
    35,
    40,
    51,
    52,
    88,
    91,
    123,
    148,
    187,
    232,
    235,
    267,
    403,
    427,
]
fvals = [1, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
U = [3, 4, 6, 8, 12]


def factors(v):
    fac = factorint(v)
    assert math.prod(a**b for a, b in fac.items()) == v and all(isprime(a) for a in fac)
    return max(fac), math.prod(a**b for a, b in fac.items() if a > 5000)


def main():
    rng = random.Random(0xCAFE)
    ctrl = random.Random(0x20_261_214)
    out = Path("matched.csv")
    rows = []
    for D in Dvals:
        for f in fvals:
            seen = set()
            for _ in range(1000 // len(fvals)):
                t = rng.randrange(-(2**31), 2**31 + 1)
                p, rem = divmod(t * t + D * f * f, 4)
                if rem or p < 5 or p in seen or not isprime(p):
                    continue
                seen.add(p)
                n = p + 1 - t
                if n <= 4:
                    continue
                bound = math.isqrt(4 * p)
                nc = p + 1 - ctrl.randint(-bound, bound)

                q, r = factors(n)
                for u in U:
                    limit = max(2, round(p ** (1 / u)))
                    assert is_B_smooth(n, limit) == (q <= limit)
                qc, _ = factors(nc)
                rows.append((-D, f, t, p, n, nc, q, qc, r))
    with out.open("w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(
            [
                "D",
                "f",
                "t",
                "p",
                "order",
                "uniform",
                "largest_factor",
                "uniform_largest_factor",
                "residual_over_5000",
            ]
        )
        w.writerows(rows)
    assert len(rows) == 765
    print(
        "N",
        len(rows),
        "distinct p",
        len({x[3] for x in rows}),
        "bits",
        Counter(x[3].bit_length() for x in rows),
    )
    for u in U:
        counts = Counter()
        for D, f, t, p, n, nc, q, qc, r in rows:
            B = max(2, round(p ** (1 / u)))
            counts[q <= B, qc <= B] += 1
            counts["cap"] += int(r == 1 or (r <= B and isprime(r)))
        pos, neg = counts[True, False], counts[False, True]
        hit = pos + counts[True, True]
        print(
            u,
            counts,
            "CM",
            hit,
            "control",
            neg + counts[True, True],
            "paired exact nominal p",
            binomtest(pos, pos + neg).pvalue if pos + neg else "NA",
            "CI",
            binomtest(hit, len(rows)).proportion_ci(),
        )

    # Second panel with one pre-existing and 31 additional draws per prime.
    # Conditional permutation null: CM and 32 uniform integer labels exchangeable within each stratum.
    panel = []
    for D, f, t, p, n, nc, q, qc, r in rows:
        bound = math.isqrt(4 * p)
        extra = [p + 1 - ctrl.randint(-bound, bound) for _ in range(31)]
        qs = [qc] + [factors(v)[0] for v in extra]
        panel.append((D, p, q, qs))
    with out.with_name("controls.csv").open("w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["p"] + [f"largest_factor_{i}" for i in range(32)])
        for D, p, q, qs in panel:
            w.writerow([p] + qs)
    for u in U:
        dist = [1.0]
        sample = uniform = 0
        for D, p, q, qs in panel:
            B = max(2, round(p ** (1 / u)))
            hits = sum(x <= B for x in qs)
            sample += q <= B
            uniform += hits
            prob = (hits + int(q <= B)) / 33
            dist = [
                x * (1 - prob) + y * prob for x, y in zip(dist + [0.0], [0.0] + dist)
            ]
        assert (sample, uniform) == {3: (21, 1009), 4: (1, 108)}.get(u, (0, 0))
        print(
            "u",
            u,
            "CM",
            sample,
            "control",
            uniform,
            "control rate",
            uniform / (32 * len(panel)),
            "conditional p (upper, lower)",
            sum(dist[sample:]),
            sum(dist[: sample + 1]),
        )


if __name__ == "__main__":
    main()
