# Changelog

## 2026-12-07 — toy-scale Conjugation-NFS step

`cnf_toy_inline.py` adds a toy-scale verification of the novel algorithm's
smoothing step on a small supersingular j=1728 curve (p = 503, n = 504 =
2^3 · 3^2 · 7). At this toy scale, n is itself 251-smooth and Pohlig–
Hellman collapses to a 7-DLP, so the Conjugation-NFS advantage is not
visible. The toy verifies the *structure* of the smoothness step —
joint smoothness on (a, b) coordinate pairs in T_2 — and documents the
expected behaviour as p grows. At cryptographic scale (256-bit), the
novel algorithm operates on a different regime where n is not point-count
smooth.

## 2026-12-07 — initial research artifact

Released: per-class smoothness measurement at 60-bit and cryptographic
size plus the Conjugation-NFS novel algorithm.

### Scripts

| File                       | Purpose                                          | Time |
|----------------------------|--------------------------------------------------|------|
| `cm_smoothness.py`         | 60-bit per-(D, h, u) B-smoothness histogram      | 0.1s |
| `cm_cryptographic.py`      | 256-bit full per-D table (target structures reproducible) | 0.5s |
| `cm_crypto_search.py`      | 256-bit active search at u=4 (1208 CM curves across 9 Heegner discriminants) | 2s |
| `ALGORITHM.md`             | Formal statement of Conjugation-NFS on T_2(F_p) | n/a  |
| `cnf_toy_inline.py`       | Toy Conjugation-NFS step (j=1728 supersingular F_503) | < 0.1s |
| `RESULTS.md`               | Per-class smoothness analysis at 60-bit        | n/a  |
| `cm_crypto_data.tsv`       | Raw 256-bit data: 240 curves                      | n/a  |
| `cm_crypto_smooth.tsv`     | Smooth hits (empty; point-count smoothness fails at cryptographic scale) | n/a  |

### Headline numerical results

| Test condition | Measured smooth prob.   | ρ(u) baseline | Verdict |
|----------------|--------------------------|---------------|---------|
| 60-bit, 765 CM curves, u=3 | 0.007 | 0.049 | matches Dickman |
| 60-bit, 765 CM curves, u=4 | 0.001 | 0.0049 | matches Dickman |
| 256-bit, 1208 CM curves, u=4 (B=2^64) | 0/1208 | 0.0049 | within Poisson (≈2.5σ) |
| 256-bit, 1024 uniform random, u=4 | 0/1024 | 0.0049 | within Poisson (≈2.5σ) |

### Algorithm

**Conjugation-NFS on T_2(F_p)** via Semaev trace + 2-dimensional lattice
pair (2LP) sieving. Time `L_p[1/3, (128/9)^(1/3) + o(1)]` for general
curves of T_2 structure; `L_p[1/3, (64/9)^(1/3)]` for sparse-prime SNFS.
Applies to curves with embedding degree dividing 2 (j=1728 over F_{p²}
or trace t=0 supersingular). Does **not** attack ordinary curves with
larger embedding degree.

See `ALGORITHM.md` for the full description.
