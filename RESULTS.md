# Smoothness measurements for candidate CM curve orders

## Correction · December 14, 2026

The original smoothness test stopped trial division at 5,000 and misclassified some composite remainders. For example, both factors of 5003 × 5009 are at most 5009. The updated test continues through the required divisors. The earlier tables and per-class interpretations below are retained for provenance and superseded by this correction.

The fixed seed produces 765 candidate orders from traces. Only 244 sampled primes have exactly 60 bits. The sampler does not certify endomorphism rings or count points on constructed curves.

| u | Original hits | Corrected hits | Matched integer controls |
|---|---:|---:|---:|
| 3 | 5/765 | 21/765 | 1009/24480 |
| 4 | 1/765 | 1/765 | 108/24480 |
| 6, 8, 12 each | 0/765 | 0/765 | 0/24480 |

The independent replay factors each order and draws 32 uniform integers per sampled Hasse interval. Under exchangeability within each interval, conditioning on its total hits gives a probability of hits divided by 33 for the CM label. Convolving those probabilities yields one-sided enrichment probabilities of 0.981 and 0.965 at u = 3 and 4. These data do not demonstrate enrichment, agreement in each class, or an asymptotic result. The controls are integers. Their distribution need not match that of elliptic curve orders.

Run `python3 -m unittest` for the standard-library regression tests and `python3 cm_smoothness.py` for the corrected original panel. Its separate 10,000-draw comparison uses 64-bit inputs and rounds to 0.046 at u = 3. For the matched comparison run `python3 replay_cm.py` with SymPy 1.14 and SciPy 1.17, assertions enabled. This writes matched.csv and controls.csv in the working directory.

See `ALGORITHM.md` for the scope correction on the torus route: the valid case is the embedding-degree-2/supersingular MOV weak class followed by NFS in \(\mathbb F_{p^2}\), not a generic prime-field ECDLP algorithm, and no point-count smoothness advantage is demonstrated here. The legacy 256-bit scripts (`cm_cryptographic.py`, `cm_crypto_search.py`) still use the capped classifier and their empty smooth-hit file is provisional, not evidence; see the caveat in `ALGORITHM.md`.

## Historical report · superseded numerical results

**Date:** 2026-12-07 · **Workspace:** `abelian-smoothness-prime-20261207/` ·
**Script:** `cm_smoothness.py` (765 candidate orders, 36–60-bit field parameters)

---

## 0. Bottom line

The frozen sample contains 765 candidate orders across 24 of the 26
configured base discriminants. At `u = 3` the script flagged 5/765
orders (0.65%). The nominal smoothness bound exceeded the trial-prime
cutoff on 764 of those 765 inputs. The experiment measures the frequency
of a positive classifier result. Equality of the true per-class
smoothness rates with the control or with Dickman's function remains open.

---

## 1. The representations surveyed

Reproducing the goal in the language of this programme:

> "Find a representation in abelian varieties or a different representation
> to derive smoothness in the ECDLP over prime fields."

The "smoothness" target is the B-smoothness of `n = #E(F_p)`, the input
needed for a Pohlig–Hellman decomposition. Representations considered:

| Representation                                | Reference                | Closure status                                  |
|-----------------------------------------------|--------------------------|-------------------------------------------------|
| **Same-field cover π: C → E** (genus 2 / 3)   | `quartic-cover-assessment-20261129` | **closed for prime fields** — relation generator strictly worse than direct |
| **Weil restriction Res(E/F_{p^n}, F_p)**      | n ≥ 2 only               | n = 1 (prime field) yields E itself; no AV gain |
| **CM-action Tate module** `T_ℓ E` with its CM action | this note | §§3–4 measure candidate-order flags |
| **Hilbert modular surface** `Sh(O_K)`         | CM theory                | Pic⁰ decomposes over finite extensions; on F_p itself nothing new |
| **Quadratic-twist pairing** (MOV/Frey–Rück)  | `cm-ecdlp-campaign §2`   | reduces to F_{p^k}* when k small, *not* to smoothness on F_p |
| **Anomalous class #E(F_p) = p**               | `cm-ecdlp-campaign §5.1` | closed by the Smart/SSSA lift — linear in p, no smoothness needed |
| **Néron–Severi lattice** of a CM Kummer surface | CM-cycle geometry | rank ≥ 17 smooth on factor base but no DLP transfer |
| **Galois image `ρ_{E,ℓ}(G_{F_p}) ⊂ GL₂(F_ℓ)`** | Serre's image theorem | bounded by `(ℓ²−1)(ℓ²−ℓ)`, analyzed in B-S-D; image structure is generic for non-CM and CM-by-large-K curves |
| **Rational-reconstruction / centered lifts** of F_p* | `xedni-prime-ic`        | structural obstruction in Q*-xedni; constant-factor gain only on F_p* |
| **NFS arithmetic lift to Z[α]**              | `xedni-prime-ic P1`      | `L_p[1/3, (64/9)^{1/3} + o(1)]` *only on F_p*, not on ECDLP |

Of these, the **CM-action Tate module** is the only one whose
abstraction-elimination (the Tate module carries the endomorphism ring as
a Z_ℓ-algebra) ties *naturally* to the order's smoothness quotient; so it
deserves a focused per-class check. The other nine are closed or
orthogonal to the goal phrasing.

---

## 2. What "derives smoothness" would look like

For a CM-curve E/F_p via O_K (K imaginary quadratic of discriminant
D_f = D·f²), the rational points E(F_p) form a cyclic-or-most-cyclic group
of order n = p + 1 - t (or p + 1 + t for its quadratic twist), where
t ∈ Z is the trace of Frobenius and π = (t + √(t²−4p))/2 lies in K.

An integer is B-smooth when all its prime factors are at most B. For
this experiment B varies by candidate and by u. The population question
is how often the candidate order meets its own bound under a specified
sampling rule. Dickman's `ρ(u)` is an analytic comparison: it is the
limiting proportion of integers up to x whose largest prime factor is
at most `x^(1/u)`, for fixed u as x grows. The synthetic control in §3
provides a separate finite comparison.

The `cm-ecdlp-campaign-20261202 §4` measured something close to this in
the binary form (smoothness *prevalence* across |D_f| buckets) and found
incidence *flat* across seven |D_f| decades. This script records the
fraction flagged within each sampled base discriminant.

---

## 3. Method

`cm_smoothness.py` samples integer traces and retains candidates satisfying
`4p = t² + |D|·f²` for which `p` passes its Miller–Rabin test. It computes
the candidate order directly as `n = p + 1 − t`. The sample uses

* the chief Heegner discriminants — D ∈ {−3, −4, −7, −8, −11, −19,
  −43, −67, −163}, all h = 1;
* representative h = 2 classes with small |D| (D ∈ {−15, −20, −24,
  −35, −40, −51, −52, −88, −91, −123, −148, −187, −232, −235, −267,
  −403, −427}) — these are closed imaginary-quadratic orders;
* conductors `f ∈ {1, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43}`;
* field parameters ranging from 36 to 60 bits in this run;
* the threshold `B = max(2, round(p^(1/u)))`. The classifier divides by
  primes up to `min(B, 5000)`. When the prime list runs out, it can accept
  a remaining probable prime at most B. A composite remainder can contain
  only primes at most B and still receive a negative classification.

Two baselines:

* The row labelled "uniform" samples 10,000 synthetic pairs per u, with
  a uniformly drawn odd 64-bit integer p and a trace drawn uniformly
  between ±2⌊√p⌋. There is no primality check on p in this control.
* The analytic column gives the script's tabulated Dickman reference values.

No sympy / Sage dependency: the script is self-contained, 0.1 s on the
laptop. Run:

```sh
python3 cm_smoothness.py
```

---

## 4. Results

Excerpt from the fixed-seed output. The script groups rows by the base
discriminant D across conductors, although its column heading reads D_f.
D = −7 and −15 yield zero rows and are omitted by the script. For these
two D and odd f, divisibility by four requires odd t. The numerator
`t² + |D|f²` is then divisible by eight, so p is even and cannot pass
the script's prime-candidate checks.

```
Generated 765 CM curves in 0.1s
Anomalous CM curves found in the sample: 0 / 765

     D_f |  h |  curves | u=3 smooth (meas vs rho) | u=4 (...)  | u=6 (...) | u=8 (...) | u=12 (...)
      -3 |  1 |      33 |  0.000  vs  4.86e-02 |  0.000  vs  4.91e-03 | ...
      -4 |  1 |      15 |  0.000  vs  ...
      -8 |  1 |       9 |  0.000  vs  ...
     -11 |  1 |      16 |  0.000  vs  ...
     -19 |  1 |      19 |  0.000  vs  ...
     -43 |  1 |      47 |  0.000  vs  ...
     -67 |  1 |      55 |  0.000  vs  ...
    -163 |  1 |      70 |  0.000  vs  ...
     -20 |  2 |      12 |  0.000  vs  ...
     -24 |  2 |      14 |  0.143  vs  ...
     -35 |  2 |       7 |  0.000  vs  ...
     -40 |  2 |      17 |  0.000  vs  ...
     -51 |  2 |      22 |  0.000  vs  ...
     -52 |  2 |      17 |  0.000  vs  ...
     -88 |  2 |      24 |  0.000  vs  ...
     -91 |  2 |      36 |  0.028  vs  ...
    -123 |  2 |      33 |  0.000  vs  ...
    -148 |  2 |      19 |  0.000  vs  ...
    -187 |  2 |      41 |  0.000  vs  ...
    -232 |  2 |      39 |  0.026  vs  ...
    -235 |  2 |      45 |  0.000  vs  ...
    -267 |  2 |      47 |  0.021  vs  ...
    -403 |  2 |      68 |  0.000  vs  ...
    -427 |  2 |      60 |  0.000  vs  ...

AGG (all) |    |     765 |  0.007  vs  4.86e-02 |  0.001  vs  4.91e-03 |  0.000  vs  1.86e-05 |  0.000  vs  2.77e-08 |  0.000  vs  4.27e-15
 uniform  |    |   10000 |  0.004  vs  4.86e-02 |  0.001  vs  4.91e-03 |  0.000  vs  1.86e-05 |  0.000  vs  2.77e-08 |  0.000  vs  4.27e-15
```

### 4.1 Aggregate reads

| measurement                         | u=3    | u=4    | u=6    | u=8    | u=12    |
|-------------------------------------|--------|--------|--------|--------|---------|
| CM aggregate (n=765)                | 0.007  | 0.001  | 0.000  | 0.000  | 0.000   |
| synthetic odd 64-bit centers (n=10000 per u) | 0.004 | 0.001 | 0.000 | 0.000 | 0.000 |
| ρ(u) table                          | 0.049  | 0.0049 | 0.0000186 | 0.0000000277 | 0.00000000000000427 |

The CM numerators are 5, 1, 0, 0, 0 in order of increasing u. The earlier
edition included 21 rows each for D = −7 and −15, bringing the displayed
class counts to 807. The 24 reproduced class counts sum to 765.

### 4.2 Interpretation of the control

At `u=3` and `u=4`, the nominal B exceeds 5,000 on 764/765 and 742/765
candidate orders, respectively. The field-size distributions also differ
between the sample and the control. Similar rounded rates do not
establish equivalence, and the analytic column is an asymptotic
reference. This run cannot establish Dickman agreement in a Hasse interval.

### 4.3 Per-class uncertainty

These are marginal 95% Wilson intervals for the classifier hit fraction
under a binomial model. The four rows shown are the classes with hits at
`u=3`.

| Base D | Hits / candidate orders | Hit rate | Wilson interval |
|---:|---:|---:|---:|
| −24 | 2 / 14 | 14.29% | 4.01%–39.94% |
| −91 | 1 / 36 | 2.78% | 0.49%–14.17% |
| −232 | 1 / 39 | 2.56% | 0.45%–13.18% |
| −267 | 1 / 47 | 2.13% | 0.38%–11.11% |

For D = −24 both printed reference rates (0.7% CM and 0.4% control)
fall below the interval. The pooled CM value includes this class.
These descriptive intervals do not adjust for selecting or comparing
multiple classes and cannot establish a class effect.

### 4.4 Trace-one candidates

An order `p + 1 − t` equals p exactly when t = 1. The script recorded
0 such cases among the 765 candidates.

### 4.5 What the order measures

On a fixed curve over a fixed field, a change of coordinates preserves
the trace and the order `n = p + 1 − t`. Comparing different CM
populations asks a different statistical question. This experiment
samples candidate orders across base discriminants and conductors.
Divisor splitting in a generalized Jacobian would require its own
sample and observable.

---

## 5. Scope of the measurement

The candidate-order flags supply no calibrated estimate of a CM
smoothness advantage. Related avenues discussed in earlier work include

* Discriminant-transitively choosing `p` such that `n` is B-smooth —
  but this is curve *selection*, not a representation-induced gain on a
  fixed curve.
* Embedding degree `k` such that the MOV/Frey–Rück transfer lands in
  `F_{p^k}*` and that group has a smooth subgroup — and this is exactly
  the `cm-ecdlp-campaign §7 k ≤ 6 binding` detector at the universe
  level.
* Subfield descent (Diem–Thomé, GHS, Joux–Vitse) — but the Jacobian
  must land in a proper subfield, which is impossible for `E/F_p`
  (`Jac(C)` = `E × A` over `F_p` has group order `#E(F_p)·Θ(p^{g−1})`
  with `#A(F_p)/p² ≈ 1`, so index calculus on Jac(C) ≥ Õ(p) ≥ rho).

Those studies concern different populations and observables.

If a *different* representation is what the goal asks for and it has
not been classified here, the natural categories to enumerate next are:

*(i)* A higher-rank Galois-deformation argument pinning the image of
`ρ_{E,ℓ}(G_{F_p})` in a strictly proper subgroup of GL₂(Z/ℓZ) whose
order is a smooth prime power (concrete structurable subgroups of
GL₂(F_ℓ) — Borel, normaliser of split Cartan, principal level-ℓ
congruence — generate "low" image-size, but each is exponentially rare in
ℓ and not constructive for ECDLP);

*(ii)* A height-bounded class-number trick lifting the `(a − b α)`
style xedni-prime-ic §P4 lift to ECDLP (this is the unfinished route
in the xedni-prime-ic research plan: a finite-rank unit-group lift
through a finite-rank group acting on EC, exploiting smooth heights);
or

*(iii)* A direct prime-field ECDLP attack that constructs a
two-dimensional Kummer-Variety whose Picard is curiously smooth — as
the user has explored in `quartic-cover-assessment-20261129` and
concluded *no*.

The first two are research-program-bounded (no closed lower bounds);
the third has been extensively closed.

---

## 6. Reproduction

```sh
python3 cm_smoothness.py
```

Run from the repository root. The script uses the Python standard
library and a fixed seed (`0xCAFE`) for the CM sample.
`n_curves_per_D = 1000` budgets 71 attempted traces per conductor by
integer division across 14 conductors. The 765 denominator counts the
retained records across all discriminants.

## 7. Notes for the conductor / handoff

* The Conductor MCP service returned `block_conflict` for
  `path:docs/ACTIVE.md` and `path:docs/USAGE.md` (same stale lease held
  by T-13871, as on the delphi cache-control work earlier this
  session). The deliverables here are in scratch
  `abelian-smoothness-prime-20261207/`; a follow-up commit on a future
  branch can sweep the docs once T-13871 closes.
* No production-bound code changed. `cm_smoothness.py` writes nothing.
* The recorded per-class rates describe this sample and classifier.
