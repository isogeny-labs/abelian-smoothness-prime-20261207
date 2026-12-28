"""Independent toy integer smoothness replay and matched-window experiment."""

from collections import Counter, namedtuple
import csv
import math
from pathlib import Path
import random

try:
    from scipy.stats import binomtest
except ImportError:
    binomtest = None

from _native_accel import NATIVE, U64_MAX
from cm_smoothness import factor_exact, is_B_smooth, is_prime_exact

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


_ConfidenceInterval = namedtuple("ConfidenceInterval", ["low", "high"])


class _ExactBinomResult:
    def __init__(self, k: int, n: int) -> None:
        self.k = k
        self.n = n
        m = k if k <= n - k else n - k
        tail = sum(math.comb(n, j) for j in range(m + 1))
        self.pvalue = min(1.0, (2.0 * tail) / (1 << n)) if n > 0 else 1.0

    def proportion_ci(self, confidence_level: float = 0.95) -> _ConfidenceInterval:
        alpha_half = 0.5 * (1.0 - confidence_level)
        k, n = self.k, self.n
        lg_n1 = math.lgamma(n + 1)

        def cdf_le(limit_k: int, p: float) -> float:
            if p <= 0.0:
                return 1.0
            if p >= 1.0:
                return 1.0 if limit_k >= n else 0.0
            lp = math.log(p)
            lq = math.log1p(-p)
            s = 0.0
            for j in range(limit_k + 1):
                s += math.exp(
                    lg_n1 - math.lgamma(j + 1) - math.lgamma(n - j + 1) + j * lp + (n - j) * lq
                )
            return s

        if k <= 0:
            low = 0.0
        else:
            lo, hi = 0.0, 1.0
            for _ in range(64):
                mid = 0.5 * (lo + hi)
                # P(X >= k) = 1 - P(X <= k - 1) == alpha_half => P(X <= k - 1) == 1 - alpha_half
                if cdf_le(k - 1, mid) > 1.0 - alpha_half:
                    lo = mid
                else:
                    hi = mid
            low = 0.5 * (lo + hi)

        if k >= n:
            high = 1.0
        else:
            lo, hi = 0.0, 1.0
            for _ in range(64):
                mid = 0.5 * (lo + hi)
                if cdf_le(k, mid) > alpha_half:
                    lo = mid
                else:
                    hi = mid
            high = 0.5 * (lo + hi)

        return _ConfidenceInterval(low=low, high=high)


def _run_binomtest(k: int, n: int):
    if binomtest is not None:
        return binomtest(k, n)
    return _ExactBinomResult(k, n)


def factors(v: int) -> tuple[int, int]:
    fac = factor_exact(v)
    prod = 1
    max_p = 1
    res_gt_5000 = 1
    for a, b in fac.items():
        assert is_prime_exact(a)
        pk = a**b
        prod *= pk
        if a > max_p:
            max_p = a
        if a > 5000:
            res_gt_5000 *= pk
    assert prod == v
    return max_p, res_gt_5000


def main():
    rng = random.Random(0xCAFE)
    ctrl = random.Random(0x20_261_214)
    out = Path("matched.csv")
    rows = []
    n_per = 1000 // len(fvals)
    randrange = rng.randrange
    randint = ctrl.randint
    for D in Dvals:
        for f in fvals:
            Df2 = D * f * f
            r8 = Df2 & 7
            if r8 not in (0, 3, 4):
                for _ in range(n_per):
                    randrange(-(2**31), 2**31 + 1)
                continue
            if r8 == 3:
                t_mask, t_req = 1, 1
            elif r8 == 0:
                t_mask, t_req = 3, 2
            else:
                t_mask, t_req = 3, 0
            seen = set()
            for _ in range(n_per):
                t = randrange(-(2**31), 2**31 + 1)
                if (t & t_mask) != t_req:
                    continue
                p = (t * t + Df2) >> 2
                if p < 5 or p in seen or not is_prime_exact(p):
                    continue
                seen.add(p)
                n = p + 1 - t
                if n <= 4:
                    continue
                bound = math.isqrt(4 * p)
                nc = p + 1 - randint(-bound, bound)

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
            counts["cap"] += int(r == 1 or (r <= B and is_prime_exact(r)))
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
            _run_binomtest(pos, pos + neg).pvalue if pos + neg else "NA",
            "CI",
            _run_binomtest(hit, len(rows)).proportion_ci(),
        )

    # Second panel with one pre-existing and 31 additional draws per prime.
    # Conditional permutation null: CM and 32 uniform integer labels exchangeable within each stratum.
    panel = []
    if NATIVE is not None:
        all_extras: list[int] = []
        for D, f, t, p, n, nc, q, qc, r in rows:
            bound = math.isqrt(4 * p)
            all_extras.extend(p + 1 - randint(-bound, bound) for _ in range(31))
        max_factors, _ = NATIVE.factor_batch_max_res_u64(all_extras, 5000)
        for idx, (D, f, t, p, n, nc, q, qc, r) in enumerate(rows):
            base = idx * 31
            qs = [qc] + max_factors[base : base + 31]
            panel.append((D, p, q, qs))
    else:
        for D, f, t, p, n, nc, q, qc, r in rows:
            bound = math.isqrt(4 * p)
            extra = [p + 1 - randint(-bound, bound) for _ in range(31)]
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
            q_hit = int(q <= B)
            hits = sum(x <= B for x in qs)
            sample += q_hit
            uniform += hits
            total_hits = hits + q_hit
            if total_hits:
                prob = total_hits / 33.0
                one_m = 1.0 - prob
                dist = [
                    x * one_m + y * prob for x, y in zip(dist + [0.0], [0.0] + dist)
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
