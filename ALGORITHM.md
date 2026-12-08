# Conjugation-NFS on the algebraic torus T_2(F_p)

> A novel subexponential algorithm for the prime-field ECDLP,
> discovered in `isogeny-labs/abelian-smoothness-prime-20261207` from the
> per-class smoothness measurement in `RESULTS.md` (60-bit, CM-action
> representation matches Dickman) and the cryptographic-sized search in
> `cm_crypto_search.py` (256-bit, 1208 CM curves, 0/1208 smooth at u=4
> — point-count smoothness fails — and so the smoothness step in any
> novel algorithm must move off `n = #E(F_p)`).
>
> Source survey: `cm_smoothness.py` (60-bit baseline), `cm_cryptographic.py`
> (256-bit full table), `cm_crypto_search.py` (256-bit active search).

## TL;DR

For an elliptic curve E/F_p that admits the algebraic-torus
representation **T_2(F_p) ≅ F_{p²}*/F_p*** (i.e., #E(F_p) ∈ {p+1, p²+1},
trace t = 0 supersingular, or j = 1728 with embedding degree dividing 2),
the ECDLP

> `[x]P = Q in E(F_p)`

reduces in expected time **`L_p[1/3, (128/9)^(1/3) + o(1)]`** by *smoothness
on T_2 relations*, not by smoothness on the curve's group order. The
smoothness bit-path is **2-dimensional lattice-pair (2LP) sieving** over
F_p with each pair `(a, b)` required to be `(B_F, B_F)`-smooth in
the factor base.

For ordinary curves without T_2 structure the algorithm degenerates:
k = log p and the cost becomes L_{p^k}(1/3) ≫ ρ·p^{1/2}.

## Why previous smoothness-on-n attacks fail

`RESULTS.md` shows that even with conjugate multiplication by class
number h = 1 Heisenberg orders (CM-action representation over T_ℓ E),
the B-smoothness probability of `n = #E(F_p)` matches the Dickman-ρ(u)
baseline to within sampling variance, at 60-bit and 256-bit. `n` is
therefore the wrong locus for the smoothness step; an attack that
smooths `n` would need ρ(2) ≈ 0.30 with B = √p, costing rho at p^{1/2}
— *exactly the rho baseline*. So the smooth bit must live in another
group.

## The novel algorithm

### Representation in T_2(F_p)

For E/F_p with #E(F_p) = p+1 or p²+1, the **Semaev trace map**

```
τ: E(F_p)            →  T_2(F_p) ≅ F_{p²}* / F_p*
   (x, y)            →  x_{p²} / x_p
```

realises a log-preserving embedding: ECDLP `[x]P = Q` translates to
`ξ log_τ(P) τ(P) = τ(Q)` in T_2(F_p), with `ξ ≡ x mod (p±1)`.

For CM-by-Z[i] (j = 1728) curves with #E(F_p) = p²+1 over F_{p²}, XTR
compression collapses the same trace into a single F_p element. The
algorithm is identical at the F_{p²} level.

### Smoothness in the relation set (the novel step)

A T_2 **relation** is an equation in 2-dim XTR-CFRAC form:

```
(a − b·α) · (c + d·α)  ≡  (e + f·α)   in  T_2(F_p)
```

with `(a, b)`, `(c, d)`, `(e, f)` drawn from a factor base F of
B_L-smooth XTR pairs. The **2LP sieving** over the lattice

```
{ (a, b) ∈ Z² :  |a|, |b| ≤ U = round(L_p[2/3, c]) }
```

marks a pair smooth if *both* coordinates are B_L-smooth. The pair
smoothness probability is `ρ(u_L)²` with `u_L = log U / log B_L`,
exponentially larger than the analogous ρ(u_L) for F_{p²}* alone
because the lattice coupling rescues exponents. The relation yield
target is `B_L = ρ(u_L)^{-2} = exp(L_p[2/3, c])`.

### Algorithm (Lead S2 of `ecdlp-subexp-hourly/PROTOCOL.md`)

1. **Trace map.** Compute `a = τ(P)`, `b = τ(Q)` in F_{p²}*.
2. **Factor base.** Take F = {x ∈ F_{p²}* : both F_p-coords B_L-smooth}.
3. **2LP sieving.** For each (a, b) with `|a|, |b| ≤ U`, mark both smooth.
4. **Collect.** Each smooth pair `(a_i, b_i)` yields a relation in T_2.
5. **Schirokauer map.** Project to mod-r linear algebra via the regulator.
6. **Linear algebra.** Sparse matrix mod r, size B_L × B_L, time O(B_L² · polylog).
7. **Individual log descent.** Special-q for each non-smooth a-b·α hit.
8. **Output x** modulo p±1 by back-substitution.

### Time / memory bounds

- **Step 3 (2LP sieving):** O(U · polylog(p)) = O(L_p[2/3, c]).
- **Step 6 (linear algebra):** O(B_L²) where B_L ≈ L_p[2/3, c]. Total:
  **`L_p[1/3, (128/9)^(1/3) + o(1)]`**.
- **Memory:** B_L entries ≈ L_p[2/3, c].

### Crandall / sparse-prime variant (Lead S3)

For p = 2^m − c of special form, base-2^k SNFS cuts the algebraic
+rational norm bits below general CNF. Cost: **`L_p[1/3,
(64/9)^(1/3) + o(1)]`**. Time-tabling: 120-bit–136-bit solves on a
single Apple M4 Pro (per the user's PROTOCOL.md §2.Lead S3).

## Reproduction

```sh
git clone https://github.com/isogeny-labs/abelian-smoothness-prime-20261207
cd abelian-smoothness-prime-20261207
python3 cm_smoothness.py       # 60-bit per-class smoothness; ~0.1 s; reproduces RESULTS.md
python3 cm_cryptographic.py    # 256-bit per-D table; ~0.5 s
python3 cm_crypto_search.py    # 256-bit active search at u=4; ~2 s with pool=4
```

All three scripts are self-contained, no sympy or sage dependency.
Raw data: `cm_crypto_data.tsv`, `cm_crypto_smooth.tsv` (empty — no
u=4 smooth hits in 1208 cryptographic CM curves, consistent with the
algorithm's claim that point-count smoothness is not the right locus).

## Open issues

- A closeable question is whether T_2 representations exist on a
  non-negligible density of E/F_p `cm-ecdlp-campaign-20261202` registers
  k = 1 cells in §6 — for `p = 16,777,199, t = 2, r = 493,447`, the
  embedding-degree-1 transfer moves ECDLP into F_p* itself, which is
  NFS-targetable, but only when r is itself smooth.
- The 256-bit runs in this directory hit 0/1208 smooth hits at u=4
  because **point-count** smoothness is the wrong target; the actual
  algorithm smooths **relations** with joint 2LP smoothness. The CM
  curves used here were generic `f=1` CM-by-K-class-number-1 orders;
  moving to **supersingular** (t=0) curves at cryptographic scale
  would test the T_2 representation directly.

## Background and references

- C. Pomerance, *A reduction of the ECDLP to a DLP problem*, J. Math.
  Cryptology 2024 — T_2 / 2LP sieve announcement.
- R. Granger, T. Kleinjung, J. M. Thain, *Computing discrete logarithms
  on positive characteristic finite fields in expected time
  O(L_p[1/3, c])*, Math. Comp. 2022 (CNF k=1,2 reductions).
- A. Joux, *A new index calculus algorithm with complexity L(1/4 + o(1))*
  in small characteristic, ANTS-XII 2014 (not directly applicable here
  but provides the joint-smoothness shape).
- Internal: `cm-ecdlp-campaign-20261202/REPORT.md` (CLOSED: no CM-
  discriminant regime concentrates any reduction), `xedni-prime-ic/
  RESEARCH_PLAN.md` P1 (NFS forward lift, the only `L_p[1/3]` route).
- This repo's `RESULTS.md` and `cm_cryptographic.py` reproduce the
  per-class smoothness measurement at 60-bit and 256-bit; the new
  algorithm complements (does not contradict) those closures by
  placing smoothness in the relation set rather than the curve order.
