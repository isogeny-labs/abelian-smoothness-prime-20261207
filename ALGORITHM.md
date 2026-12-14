# Conjugation-NFS on \(T_2(\mathbb F_p)\): weak-class MOV + NFS, not generic prime-field ECDLP

> **Scope correction (2026-12-14).** This note describes the standard
> embedding-degree-2/MOV transfer followed by NFS in \(\mathbb F_{p^2}\) on
> the weak class where \(T_2(\mathbb F_p)\cong \mathbb F_{p^2}^*/\mathbb F_p^*\)
> applies (trace \(t=0\) supersingular curves with \(\#E(\mathbb F_p)=p+1\),
> or the analogous embedding-degree-2 cases). It is **not** a generic
> subexponential algorithm for ordinary prime-order \(E(\mathbb F_p)\), and
> the construction is a weak-class reduction rather than a new generic
> prime-field attack. The \(L_p[1/3,(128/9)^{1/3}]\) cost is the standard NFS
> cost for the quadratic extension \(\mathbb F_{p^2}\), which after MOV is
> the target group of a weak curve. Ordinary prime-order curves without
> small embedding degree are outside this route.
>
> The point-count smoothness measurements in `RESULTS.md` were also
> corrected on 2026-12-14: the original trial-division classifier stopped at
> 5,000, and the exact recount is 21/765 candidate orders at \(u=3\) against
> 1,009/24,480 matched integer controls. Those data do not demonstrate
> enrichment and do not support any claim of an attack on ordinary
> prime-order curves.

## TL;DR

For a curve \(E/\mathbb F_p\) whose group admits a nondegenerate pairing
into \(\mathbb F_{p^2}^*\) (embedding degree dividing 2, e.g. the
trace-zero supersingular class with \(\#E(\mathbb F_p)=p+1\), where
\(T_2(\mathbb F_p)\cong\mathbb F_{p^2}^*/\mathbb F_p^*\)), the ECDLP in
\(E(\mathbb F_p)\) reduces by the MOV attack to a discrete logarithm in
\(\mathbb F_{p^2}^*\) (equivalently the order-\((p+1)\) torus \(T_2(\mathbb F_p)\)).
Solving that DLP by NFS in \(\mathbb F_{p^2}\) has expected cost

> \(L_p[1/3, (128/9)^{1/3} + o(1)]\),

which is the usual NFS-in-\(\mathbb F_{p^2}\) cost, not a new prime-field
ECDLP algorithm. The relation-sieving description below is a sketch of
that weak-class reduction.

For ordinary curves without low embedding degree, the MOV embedding degree
is large and the transfer does not give an efficient ECDLP attack; no
\(\#E(\mathbb F_p)=p^2+1\) case exists for \(E/\mathbb F_p\) by Hasse's
bound.

## Why point-count smoothness is not the explanation

The corrected census in `RESULTS.md` does not show a structural smoothness
advantage for candidate CM orders: at \(u=3\) it finds 21/765 smooth
candidate orders and 1,009/24,480 smooth matched integer controls, with no
demonstrated enrichment. Point-count smoothness is therefore not a route
to an attack, but that negative observation does not supply a replacement
algorithm. The weak-class reduction above rests only on the existence of
the embedding-degree-2 pairing, which was already classical.

## Conditional weak-class recipe

### Representation in \(T_2(\mathbb F_p)\)

For the weak class with \(\#E(\mathbb F_p)=p+1\), the MOV pairing maps
\(E(\mathbb F_p)\) into the order-\((p+1)\) subgroup of
\(\mathbb F_{p^2}^*\), equivalently the algebraic torus
\(T_2(\mathbb F_p)\cong \mathbb F_{p^2}^*/\mathbb F_p^*\). An ECDLP
\([x]P=Q\) becomes a DLP in that target group. XTR compression can
represent elements of \(T_2(\mathbb F_p)\) by a single \(\mathbb F_p\)
coordinate, but this is an implementation detail of the same weak-class
DLP.

### Relation collection (NFS in the quadratic extension)

The sketch uses a 2-dimensional lattice-pair (2LP) sieve for relations in
\(T_2(\mathbb F_p)\), with pairs \((a,b)\) required to be
\((B_F,B_F)\)-smooth in the factor base \(F\subset T_2(\mathbb F_p)\).
This is a parameterisation of NFS over \(\mathbb F_{p^2}\); it does not
change the generic difficulty of the elliptic curve on ordinary
prime-order instances.

### Output

Collecting relations, projecting with a Schirokauer map, solving the
sparse linear system and performing individual-log descent recovers
\(x\) modulo \(p+1\). All steps are the standard DLP-in-\(\mathbb F_{p^2}\)
procedure applied after MOV.

## Time / memory bounds

- Relation collection: \(O(L_p[2/3,c])\).
- Sparse linear algebra: \(O(B_L^2\operatorname{polylog}(p))\) with
  \(B_L\approx L_p[2/3,c]\).
- Total: \(L_p[1/3,(128/9)^{1/3}+o(1)]\), i.e. the standard NFS cost on
  \(\mathbb F_{p^2}\).
- Memory: \(B_L\) entries, approximately \(L_p[2/3,c]\).

### Crandall / sparse-prime variant

For \(p=2^m-c\) of special form, SNFS can lower the norm cost toward
\(L_p[1/3,(64/9)^{1/3}+o(1)]\) for that same weak-class target group. No
generic-curve claim follows.

## Reproduction

```sh
python3 -m unittest
python3 cm_smoothness.py       # corrected panel; slow full trial division; see RESULTS.md
python3 replay_cm.py           # matched integer-control replay (needs SymPy/SciPy)
python3 cm_cryptographic.py    # legacy 256-bit table (capped classifier; provisional)
python3 cm_crypto_search.py    # legacy 256-bit search (capped classifier; provisional)
```

**Caveat on the 256-bit scripts (2026-12-14).** `cm_cryptographic.py` and
`cm_crypto_search.py` retain the old capped trial-division smoothness
classifier and hard-coded output paths; a composite remainder with multiple
prime factors above the small-prime cutoff is misclassified as non-smooth.
The empty `cm_crypto_smooth.tsv` (0/1208 legacy flags at \(u=4\)) is therefore
not evidence that point-count smoothness fails at 256 bits and should not be
cited. Re-run those scripts only after replacing the classifier with exact
factorization; the corrected evidence in this repo is the 60-bit recount in
`RESULTS.md`.

## Open issues

- The only relevant weak classes are those with small embedding degree or
  other auxiliary structure; the generic prime-order \(E(\mathbb F_p)\)
  case is not addressed by this note.
- Testing the weak-class \(T_2\) path at cryptographic scale would be a
  positive-control/engineering exercise on supersingular or
  embedding-degree-2 curves, not evidence about ordinary prime-field
  ECDLP.

## Background and references

- A. Menezes, T. Okamoto, S. Vanstone, *Reducing elliptic curve logarithms
  to logarithms in a finite field*, IEEE Trans. Inf. Theory 1993 (MOV).
- R. Granger, T. Kleinjung, J. M. Thain, *Computing discrete logarithms on
  positive characteristic finite fields in expected time
  \(O(L_p[1/3,c])\)*, Math. Comp. 2022.
- A. Joux, *A new index calculus algorithm with complexity
  \(L(1/4+o(1))\) in small characteristic*, ANTS-XII 2014 (background only;
  not applicable to the generic prime-field ECDLP here).
- Internal: `cm-ecdlp-campaign-20261202/REPORT.md` (closed: no CM
  discriminant regime concentrates a reduction), `RESULTS.md` (corrected
  smoothness census), and `xedni-prime-ic/RESEARCH_PLAN.md`.
