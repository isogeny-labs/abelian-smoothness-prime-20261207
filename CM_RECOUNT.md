# Exact smoothness counts for the frozen integer samples

At `u = 3`, 21 of the 765 candidate orders were smooth at the original bound (2.75%), compared with 459 of 10,000 synthetic control integers (4.59%). The original classifier flagged 5 (0.65%) and 37 (0.37%), respectively. Complete factorization reverses the ordering of the two observed rates. For this recount an integer is smooth exactly when its largest prime factor is at most the bound assigned to that observation. [Original sampler and classifier](https://github.com/isogeny-labs/abelian-smoothness-prime-20261207/blob/ceb3a89d2eefb68680eba4881979739c48d2fd92/cm_smoothness.py)

| u | CM flagged / 765 | CM smooth / 765 | Control flagged / 10,000 | Control smooth / 10,000 |
|---:|---:|---:|---:|---:|
| 3 | 5 | 21 | 37 | 459 |
| 4 | 1 | 1 | 13 | 35 |
| 6 | 0 | 0 | 0 | 0 |
| 8 | 0 | 0 | 0 | 0 |
| 12 | 0 | 0 | 0 | 0 |

Every positive classifier result in these samples passed the factorization test. At `u = 3` the classifier missed 16 CM cases and 422 controls. At `u = 4` it missed 22 controls. Its trial-prime list ends at 5,000, below many of the specified bounds. A composite residual can consist entirely of primes within the bound and receive a negative flag.

The CM denominator counts candidate orders reconstructed from the published trace sampler. The same 765 orders appear at every threshold. The control draws a new block of 10,000 integers at each threshold using odd 64-bit centers and random offsets. The CM field parameters range from 36 to 60 bits. The different sampling rules preclude attributing the rate difference to complex multiplication alone. A fixed curve's order, the splitting of divisors on that curve, and the time needed to solve a discrete logarithm are separate observables. [Sampling details](RESULTS.md)

## Verification

The original commit contains the sampler and seeds. This recount reconstructed its inputs with Python 3.12.16, preserving the original floating-point bound calculation and rounding. It used the CM sampler's seed `0xCAFE` and the control seed `0xFEEDBEEF`, with one continuous control stream across all five thresholds in the listed order.

For each integer, PARI 2.17.4 returned a complete factorization. Each factor passed PARI's primality test and the product of the prime powers equalled the input integer. An independent factorization check reproduced the candidate counts. GNU `factor` independently reproduced the control counts, with exact-product checks and deterministic 64-bit primality tests on its factors.

The following SHA-256 digests identify the reconstructed inputs. Within each population, concatenate the five blocks in table order. Within each block, preserve the sampler's row order and encode each integer and its assigned bound as decimal ASCII separated by a tab, followed by a single newline. For the CM sample use the aggregate pass over all rows.

| Population | Integer–bound pairs | SHA-256 |
|---|---:|---|
| CM candidates | 3,825 | `ffebdce81b0a5fec612ca0f8365437f02e9c5e3b4745a642215089dc2c065809` |
| Synthetic controls | 50,000 | `f07f9621a91e164d28d5942c3957d1fccd203ed5d62f8cf908b24d25cc2cecff` |
