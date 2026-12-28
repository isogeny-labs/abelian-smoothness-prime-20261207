//! Native `std`-only number-theoretic kernel for `abelian-smoothness-prime-20261207`.
//!
//! Provides zero-dependency native Rust implementations and C-ABI exports for:
//! - 64-bit Montgomery arithmetic (`Mont64`), deterministic Miller-Rabin, and
//!   4x-unrolled Montgomery Brent-Pollard rho exact factorization & B-smoothness;
//! - Cornacchia's algorithm for CM norm equations `4*p = t^2 + |D| * v^2`;
//! - Multi-precision 640-bit fixed-limb (`U640`, `[u64; 10]`) CIOS Montgomery
//!   arithmetic (`MontBig`), Miller-Rabin, Lucas `V_k(P, 1) mod n` binary ladder,
//!   and Brillhart-Lehmer-Selfridge `(N + 1)` Lucas primality certificate proofs;
//! - Jacobian projective elliptic-curve arithmetic + Montgomery batch-inverted
//!   BSGS / Pohlig-Hellman solver over up to 521-bit prime fields;
//! - Chebyshev-Semaev torus symmetry counterexample verification over `F_p`.

#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::{BTreeMap, HashMap};
use std::slice;

// ============================================================================
// 1. 64-bit Montgomery Arithmetic & Exact u64 Smoothness / Factorization
// ============================================================================

const SMALL_ODD_PRIMES_54: [u64; 54] = [
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
    197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257,
];

const SINCLAIR_BASES_U64: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];

#[derive(Clone, Copy, Debug)]
pub struct Mont64 {
    pub n: u64,
    neg_inv: u64,
    r1: u64,
    r2: u64,
}

impl Mont64 {
    #[inline]
    pub fn new(n: u64) -> Self {
        debug_assert!(n >= 3 && (n & 1) == 1);
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(n.wrapping_mul(inv)));
        }
        debug_assert_eq!(n.wrapping_mul(inv), 1);
        let neg_inv = inv.wrapping_neg();
        let n128 = n as u128;
        let r1 = ((1u128 << 64) % n128) as u64;
        let r2 = (((r1 as u128) << 64) % n128) as u64;
        Self { n, neg_inv, r1, r2 }
    }

    #[inline(always)]
    pub fn one(&self) -> u64 {
        self.r1
    }

    #[inline(always)]
    pub fn to_mont(&self, a: u64) -> u64 {
        let a_red = if a >= self.n { a % self.n } else { a };
        self.redc((a_red as u128) * (self.r2 as u128))
    }

    #[inline(always)]
    pub fn from_mont(&self, a_m: u64) -> u64 {
        self.redc(a_m as u128)
    }

    #[inline(always)]
    fn redc(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.neg_inv);
        let mn = (m as u128) * (self.n as u128);
        let (sum, carry) = t.overflowing_add(mn);
        let hi = (sum >> 64) as u64;
        if carry || hi >= self.n {
            hi.wrapping_sub(self.n)
        } else {
            hi
        }
    }

    #[inline(always)]
    pub fn mul(&self, a_m: u64, b_m: u64) -> u64 {
        self.redc((a_m as u128) * (b_m as u128))
    }

    #[inline(always)]
    pub fn add(&self, a_m: u64, b_m: u64) -> u64 {
        let (s, c) = a_m.overflowing_add(b_m);
        if c || s >= self.n {
            s.wrapping_sub(self.n)
        } else {
            s
        }
    }

    #[inline(always)]
    pub fn sub(&self, a_m: u64, b_m: u64) -> u64 {
        if a_m >= b_m {
            a_m - b_m
        } else {
            self.n - (b_m - a_m)
        }
    }

    #[inline]
    pub fn pow(&self, mut base_m: u64, mut exp: u64) -> u64 {
        let mut acc = self.r1;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = self.mul(acc, base_m);
            }
            exp >>= 1;
            if exp > 0 {
                base_m = self.mul(base_m, base_m);
            }
        }
        acc
    }
}

#[inline]
pub fn binary_gcd_u64(mut a: u64, mut b: u64) -> u64 {
    if a == 0 {
        return b;
    }
    if b == 0 {
        return a;
    }
    let shift = (a | b).trailing_zeros();
    a >>= a.trailing_zeros();
    loop {
        b >>= b.trailing_zeros();
        if a > b {
            std::mem::swap(&mut a, &mut b);
        }
        b -= a;
        if b == 0 {
            return a << shift;
        }
    }
}

#[inline]
pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    if x == 0 {
        x = 1;
    }
    // Adjust exact integer bracket cleanly for large u64 near 2^64 - 1
    while x > n / x {
        x = ((x as u128 + (n / x) as u128) >> 1) as u64;
    }
    while (x + 1) <= n / (x + 1) {
        x += 1;
    }
    x
}

pub fn sieve_primes(limit: usize) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    if limit == 2 {
        return vec![2];
    }
    let half = (limit - 1) >> 1;
    let mut is_p = vec![1u8; half + 1];
    is_p[0] = 0;
    let r = (isqrt_u64(limit as u64) as usize).saturating_sub(1) >> 1;
    for i in 1..=r {
        if is_p[i] != 0 {
            let p = (i << 1) + 1;
            let mut j = (p * p - 1) >> 1;
            while j <= half {
                is_p[j] = 0;
                j += p;
            }
        }
    }
    let mut out = Vec::with_capacity((limit / 10).max(4));
    out.push(2);
    for (i, &flag) in is_p.iter().enumerate() {
        if flag != 0 {
            out.push(((i << 1) + 1) as u64);
        }
    }
    out
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if (n & 1) == 0 {
        return n == 2;
    }
    for &p in &SMALL_ODD_PRIMES_54[..15] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    if n < 59 * 59 {
        return true;
    }
    let nm1 = n - 1;
    let s = nm1.trailing_zeros();
    let d = nm1 >> s;
    let mont = Mont64::new(n);
    let one_m = mont.one();
    let neg_one_m = n - one_m;

    let bases: &[u64] = if n < 4_759_123_141 {
        &[2, 7, 61]
    } else {
        &SINCLAIR_BASES_U64
    };

    for &a in bases {
        let a_red = if a >= n { a % n } else { a };
        if a_red == 0 {
            continue;
        }
        let mut x = mont.pow(mont.to_mont(a_red), d);
        if x == one_m || x == neg_one_m {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mont.mul(x, x);
            if x == neg_one_m {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn brent_rho_u64(n: u64) -> u64 {
    debug_assert!(n >= 9 && (n & 1) == 1);
    let r = isqrt_u64(n);
    if r * r == n {
        return r;
    }
    let mont = Mont64::new(n);
    for c_raw in 1..256u64 {
        let c_m = mont.to_mont(c_raw);
        let mut y = mont.to_mont(2);
        let m_batch = 128u64;
        let mut g = 1u64;
        let mut q = mont.one();
        let mut r_step = 1u64;
        let mut x = y;
        let mut ys = y;

        while g == 1 {
            x = y;
            let mut adv = r_step;
            while adv >= 4 {
                y = mont.add(mont.mul(y, y), c_m);
                y = mont.add(mont.mul(y, y), c_m);
                y = mont.add(mont.mul(y, y), c_m);
                y = mont.add(mont.mul(y, y), c_m);
                adv -= 4;
            }
            while adv > 0 {
                y = mont.add(mont.mul(y, y), c_m);
                adv -= 1;
            }
            let mut k = 0u64;
            while k < r_step && g == 1 {
                ys = y;
                let limit = m_batch.min(r_step - k);
                let blocks = limit >> 2;
                for _ in 0..blocks {
                    let y1 = mont.add(mont.mul(y, y), c_m);
                    let y2 = mont.add(mont.mul(y1, y1), c_m);
                    let y3 = mont.add(mont.mul(y2, y2), c_m);
                    y = mont.add(mont.mul(y3, y3), c_m);
                    let d01 = mont.mul(x.abs_diff(y1), x.abs_diff(y2));
                    let d23 = mont.mul(x.abs_diff(y3), x.abs_diff(y));
                    q = mont.mul(q, mont.mul(d01, d23));
                }
                for _ in 0..(limit & 3) {
                    y = mont.add(mont.mul(y, y), c_m);
                    q = mont.mul(q, x.abs_diff(y));
                }
                g = binary_gcd_u64(q, n);
                k += m_batch;
            }
            r_step <<= 1;
        }
        if g == n {
            g = 1;
            while g == 1 {
                ys = mont.add(mont.mul(ys, ys), c_m);
                g = binary_gcd_u64(x.abs_diff(ys), n);
            }
        }
        if g > 1 && g < n {
            return g;
        }
    }
    let mut d = 3u64;
    while d <= r {
        if n.is_multiple_of(d) {
            return d;
        }
        d += 2;
    }
    n
}

fn factor_rec_u64(m: u64, out: &mut Vec<u64>) {
    if m <= 1 {
        return;
    }
    if m < 263 * 263 || is_prime_u64(m) {
        out.push(m);
        return;
    }
    let d = brent_rho_u64(m);
    factor_rec_u64(d, out);
    factor_rec_u64(m / d, out);
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    if n <= 1 {
        return Vec::new();
    }
    let mut raw = Vec::with_capacity(16);
    if (n & 1) == 0 {
        let tz = n.trailing_zeros();
        raw.resize(tz as usize, 2);
        n >>= tz;
    }
    for &p in &SMALL_ODD_PRIMES_54 {
        if p * p > n {
            break;
        }
        while n.is_multiple_of(p) {
            raw.push(p);
            n /= p;
        }
    }
    if n > 1 {
        factor_rec_u64(n, &mut raw);
    }
    raw.sort_unstable();
    let mut grouped: Vec<(u64, u32)> = Vec::with_capacity(raw.len());
    for p in raw {
        if let Some(last) = grouped.last_mut() {
            if last.0 == p {
                last.1 += 1;
                continue;
            }
        }
        grouped.push((p, 1));
    }
    grouped
}

fn check_smooth_rec_u64(m: u64, b: u64) -> bool {
    if m <= b {
        return true;
    }
    if m < 263 * 263 || is_prime_u64(m) {
        return false;
    }
    let d = brent_rho_u64(m);
    let q = m / d;
    let (hi, lo) = if d >= q { (d, q) } else { (q, d) };
    check_smooth_rec_u64(hi, b) && check_smooth_rec_u64(lo, b)
}

pub fn is_b_smooth_u64(mut n: u64, b: u64) -> bool {
    if n == 0 || b < 1 {
        return false;
    }
    if n <= b {
        return true;
    }
    if (n & 1) == 0 {
        if b < 2 {
            return false;
        }
        n >>= n.trailing_zeros();
        if n <= b {
            return true;
        }
    }
    if b < 3 {
        return false;
    }
    for &p in &SMALL_ODD_PRIMES_54 {
        if p > b {
            return n == 1;
        }
        if p * p > n {
            return n <= b;
        }
        if n.is_multiple_of(p) {
            n /= p;
            while n.is_multiple_of(p) {
                n /= p;
            }
            if n <= b {
                return true;
            }
        }
    }
    if b <= 257 {
        return n == 1;
    }
    check_smooth_rec_u64(n, b)
}

fn collect_smooth_rec_u64(m: u64, b: u64, out: &mut Vec<u64>) -> bool {
    if m <= 1 {
        return true;
    }
    if m < 263 * 263 || is_prime_u64(m) {
        if m > b {
            return false;
        }
        out.push(m);
        return true;
    }
    let d = brent_rho_u64(m);
    let q = m / d;
    let (hi, lo) = if d >= q { (d, q) } else { (q, d) };
    collect_smooth_rec_u64(hi, b, out) && collect_smooth_rec_u64(lo, b, out)
}

/// Returns `Some(sorted_prime_factors_with_multiplicity)` if `n` is `b`-smooth, else `None`.
pub fn smooth_factors_u64(mut n: u64, b: u64) -> Option<Vec<u64>> {
    if n <= 1 {
        return Some(Vec::new());
    }
    if b < 2 {
        return None;
    }
    let mut out = Vec::with_capacity(16);
    if (n & 1) == 0 {
        let tz = n.trailing_zeros();
        out.resize(tz as usize, 2);
        n >>= tz;
        if n == 1 {
            return Some(out);
        }
    }
    if b < 3 {
        return None;
    }
    for &p in &SMALL_ODD_PRIMES_54 {
        if p > b || p * p > n {
            break;
        }
        while n.is_multiple_of(p) {
            out.push(p);
            n /= p;
        }
    }
    if n == 1 {
        return Some(out);
    }
    if b <= 257 {
        return None;
    }
    let prefix_len = out.len();
    if !collect_smooth_rec_u64(n, b, &mut out) {
        return None;
    }
    out[prefix_len..].sort_unstable();
    Some(out)
}

// ============================================================================
// 2. Jacobi / Kronecker & Cornacchia CM Norm Solver (4*p = t^2 + D_abs * v^2)
// ============================================================================

pub fn jacobi_i64_u64(a: i64, mut n: u64) -> i32 {
    assert!(n > 0 && (n & 1) == 1);
    if n == 1 {
        return 1;
    }
    let mut a_mod = a.rem_euclid(n as i64) as u64;
    let mut res = 1i32;
    while a_mod != 0 {
        let tz = a_mod.trailing_zeros();
        if tz > 0 {
            a_mod >>= tz;
            if (tz & 1) != 0 && matches!(n & 7, 3 | 5) {
                res = -res;
            }
        }
        std::mem::swap(&mut a_mod, &mut n);
        if (a_mod & 3) == 3 && (n & 3) == 3 {
            res = -res;
        }
        a_mod %= n;
    }
    if n == 1 { res } else { 0 }
}

fn sqrt_mod_prime_u64(a_raw: u64, p: u64) -> Option<u64> {
    let a = a_raw % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    let mont = Mont64::new(p);
    let a_m = mont.to_mont(a);
    let one_m = mont.one();
    if mont.pow(a_m, (p - 1) >> 1) != one_m {
        return None;
    }
    if (p & 3) == 3 {
        return Some(mont.from_mont(mont.pow(a_m, (p + 1) >> 2)));
    }
    let mut q = p - 1;
    let s = q.trailing_zeros();
    q >>= s;
    let mut z = 2u64;
    while mont.pow(mont.to_mont(z), (p - 1) >> 1) == one_m {
        z += 1;
    }
    let mut m = s;
    let mut c = mont.pow(mont.to_mont(z), q);
    let mut t = mont.pow(a_m, q);
    let mut r = mont.pow(a_m, (q + 1) >> 1);
    while t != one_m {
        let mut i = 1u32;
        let mut tt = mont.mul(t, t);
        while tt != one_m {
            tt = mont.mul(tt, tt);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = mont.mul(b, b);
        }
        m = i;
        c = mont.mul(b, b);
        t = mont.mul(t, c);
        r = mont.mul(r, b);
    }
    Some(mont.from_mont(r))
}

pub fn cornacchia_cm_norm_u64(d_abs: u64, p: u64) -> Option<(u64, u64)> {
    if p < 2 || d_abs == 0 {
        return None;
    }
    let four_p = (p as u128) * 4;
    if (d_abs as u128) >= four_p {
        return None;
    }
    if !matches!(d_abs & 3, 0 | 3) {
        return None;
    }
    if p == 2 {
        let rem = 8u64.checked_sub(d_abs)?;
        if rem == 0 {
            return None;
        }
        let t = isqrt_u64(rem);
        return if t * t == rem { Some((t, 1)) } else { None };
    }
    let neg_d_mod_p = (p - (d_abs % p)) % p;
    let mut r = sqrt_mod_prime_u64(neg_d_mod_p, p)?;
    if (r & 1) != (d_abs & 1) {
        r = p - r;
    }
    let mut a = (p as u128) * 2;
    let mut b = r as u128;
    let limit = 2 * (isqrt_u64(p) as u128);
    // Exact floor(sqrt(4*p)) adjustment
    let mut lim_exact = limit;
    while (lim_exact + 1) * (lim_exact + 1) <= four_p {
        lim_exact += 1;
    }
    while b > lim_exact {
        let next = a % b;
        a = b;
        b = next;
    }
    let b_sq = b * b;
    if b_sq >= four_p {
        return None;
    }
    let rem = four_p - b_sq;
    if !rem.is_multiple_of(d_abs as u128) {
        return None;
    }
    let v2 = (rem / (d_abs as u128)) as u64;
    let v = isqrt_u64(v2);
    if v == 0 || v * v != v2 {
        return None;
    }
    Some((b as u64, v))
}

// ============================================================================
// 3. Fixed-Limb 640-bit (`U640`) Multi-Precision & CIOS Montgomery (`MontBig`)
// ============================================================================

pub const MAX_LIMBS: usize = 10;
pub const BIG_BYTE_LEN: usize = MAX_LIMBS * 8; // 80 bytes little-endian

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug, Default)]
pub struct U640(pub [u64; MAX_LIMBS]);

impl U640 {
    pub const ZERO: Self = Self([0; MAX_LIMBS]);
    pub const ONE: Self = Self([1, 0, 0, 0, 0, 0, 0, 0, 0, 0]);

    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        let mut limbs = [0u64; MAX_LIMBS];
        limbs[0] = v;
        Self(limbs)
    }

    pub fn from_le_bytes(bytes: &[u8]) -> Option<Self> {
        if bytes.len() > BIG_BYTE_LEN && bytes[BIG_BYTE_LEN..].iter().any(|&b| b != 0) {
            return None;
        }
        let mut buf = [0u8; BIG_BYTE_LEN];
        let copy_len = bytes.len().min(BIG_BYTE_LEN);
        buf[..copy_len].copy_from_slice(&bytes[..copy_len]);
        let mut limbs = [0u64; MAX_LIMBS];
        for i in 0..MAX_LIMBS {
            let mut chunk = [0u8; 8];
            chunk.copy_from_slice(&buf[i * 8..(i + 1) * 8]);
            limbs[i] = u64::from_le_bytes(chunk);
        }
        Some(Self(limbs))
    }

    pub fn to_le_bytes(&self) -> [u8; BIG_BYTE_LEN] {
        let mut out = [0u8; BIG_BYTE_LEN];
        for i in 0..MAX_LIMBS {
            out[i * 8..(i + 1) * 8].copy_from_slice(&self.0[i].to_le_bytes());
        }
        out
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.0.iter().all(|&w| w == 0)
    }

    #[inline]
    pub fn is_even(&self) -> bool {
        (self.0[0] & 1) == 0
    }

    #[inline]
    pub fn active_limbs(&self) -> usize {
        for i in (0..MAX_LIMBS).rev() {
            if self.0[i] != 0 {
                return i + 1;
            }
        }
        0
    }

    #[inline]
    pub fn bit_len(&self) -> usize {
        let k = self.active_limbs();
        if k == 0 {
            0
        } else {
            (k - 1) * 64 + (64 - self.0[k - 1].leading_zeros() as usize)
        }
    }

    #[inline]
    pub fn bit(&self, idx: usize) -> bool {
        let limb = idx >> 6;
        if limb >= MAX_LIMBS {
            false
        } else {
            ((self.0[limb] >> (idx & 63)) & 1) != 0
        }
    }

    #[inline]
    pub fn trailing_zeros(&self) -> u32 {
        for i in 0..MAX_LIMBS {
            if self.0[i] != 0 {
                return (i as u32) * 64 + self.0[i].trailing_zeros();
            }
        }
        (MAX_LIMBS as u32) * 64
    }

    #[inline]
    pub fn cmp_val(&self, other: &Self) -> std::cmp::Ordering {
        for i in (0..MAX_LIMBS).rev() {
            if self.0[i] != other.0[i] {
                return self.0[i].cmp(&other.0[i]);
            }
        }
        std::cmp::Ordering::Equal
    }

    #[inline]
    pub fn add_with_carry(&self, other: &Self) -> (Self, bool) {
        let mut out = [0u64; MAX_LIMBS];
        let mut carry = 0u128;
        for i in 0..MAX_LIMBS {
            let s = (self.0[i] as u128) + (other.0[i] as u128) + carry;
            out[i] = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry != 0)
    }

    #[inline]
    pub fn sub_with_borrow(&self, other: &Self) -> (Self, bool) {
        let mut out = [0u64; MAX_LIMBS];
        let mut borrow = 0i128;
        for i in 0..MAX_LIMBS {
            let d = (self.0[i] as i128) - (other.0[i] as i128) - borrow;
            if d < 0 {
                out[i] = (d + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                out[i] = d as u64;
                borrow = 0;
            }
        }
        (Self(out), borrow != 0)
    }

    #[inline]
    pub fn shr1_with_carry(&self, top_carry: bool) -> Self {
        let mut out = [0u64; MAX_LIMBS];
        for i in 0..(MAX_LIMBS - 1) {
            out[i] = (self.0[i] >> 1) | (self.0[i + 1] << 63);
        }
        out[MAX_LIMBS - 1] = (self.0[MAX_LIMBS - 1] >> 1) | (if top_carry { 1u64 << 63 } else { 0 });
        Self(out)
    }

    pub fn shr_bits(&self, shift: u32) -> Self {
        if shift == 0 {
            return *self;
        }
        let word_shift = (shift >> 6) as usize;
        let bit_shift = shift & 63;
        if word_shift >= MAX_LIMBS {
            return Self::ZERO;
        }
        let mut out = [0u64; MAX_LIMBS];
        for i in 0..(MAX_LIMBS - word_shift) {
            let mut v = self.0[i + word_shift] >> bit_shift;
            if bit_shift > 0 && (i + word_shift + 1) < MAX_LIMBS {
                v |= self.0[i + word_shift + 1] << (64 - bit_shift);
            }
            out[i] = v;
        }
        Self(out)
    }

    pub fn shl_bits_checked(&self, shift: u32) -> Option<Self> {
        if shift == 0 {
            return Some(*self);
        }
        if self.is_zero() {
            return Some(Self::ZERO);
        }
        if self.bit_len() + (shift as usize) > MAX_LIMBS * 64 {
            return None;
        }
        let word_shift = (shift >> 6) as usize;
        let bit_shift = shift & 63;
        let mut out = [0u64; MAX_LIMBS];
        for i in (word_shift..MAX_LIMBS).rev() {
            let mut v = self.0[i - word_shift] << bit_shift;
            if bit_shift > 0 && i > word_shift {
                v |= self.0[i - word_shift - 1] >> (64 - bit_shift);
            }
            out[i] = v;
        }
        Some(Self(out))
    }

    #[inline]
    pub fn rem_u64(&self, d: u64) -> u64 {
        let d128 = d as u128;
        let mut rem = 0u128;
        for i in (0..MAX_LIMBS).rev() {
            rem = ((rem << 64) | (self.0[i] as u128)) % d128;
        }
        rem as u64
    }

    pub fn div_rem_u64(&self, d: u64) -> (Self, u64) {
        let d128 = d as u128;
        let mut rem = 0u128;
        let mut q = [0u64; MAX_LIMBS];
        for i in (0..MAX_LIMBS).rev() {
            let cur = (rem << 64) | (self.0[i] as u128);
            q[i] = (cur / d128) as u64;
            rem = cur % d128;
        }
        (Self(q), rem as u64)
    }

    pub fn mul_checked(&self, other: &Self) -> Option<Self> {
        let ka = self.active_limbs();
        let kb = other.active_limbs();
        if ka == 0 || kb == 0 {
            return Some(Self::ZERO);
        }
        let mut acc = [0u64; MAX_LIMBS * 2];
        for i in 0..ka {
            let ai = self.0[i] as u128;
            let mut carry = 0u128;
            for j in 0..kb {
                let prod = ai * (other.0[j] as u128) + (acc[i + j] as u128) + carry;
                acc[i + j] = prod as u64;
                carry = prod >> 64;
            }
            acc[i + kb] = (acc[i + kb] as u128 + carry) as u64;
        }
        if acc[MAX_LIMBS..].iter().any(|&w| w != 0) {
            return None;
        }
        let mut out = [0u64; MAX_LIMBS];
        out.copy_from_slice(&acc[..MAX_LIMBS]);
        Some(Self(out))
    }

    pub fn pow_checked(&self, mut exp: u32) -> Option<Self> {
        let mut acc = Self::ONE;
        let mut base = *self;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = acc.mul_checked(&base)?;
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul_checked(&base)?;
            }
        }
        Some(acc)
    }
}

impl PartialOrd for U640 {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for U640 {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.cmp_val(other)
    }
}

#[inline]
pub fn add_mod_big(a: &U640, b: &U640, m: &U640) -> U640 {
    let (sum, carry) = a.add_with_carry(b);
    if carry || sum >= *m {
        sum.sub_with_borrow(m).0
    } else {
        sum
    }
}

#[inline]
pub fn sub_mod_big(a: &U640, b: &U640, m: &U640) -> U640 {
    if a >= b {
        a.sub_with_borrow(b).0
    } else {
        let diff = b.sub_with_borrow(a).0;
        m.sub_with_borrow(&diff).0
    }
}

/// Binary Stein GCD for arbitrary `U640` values.
pub fn gcd_big(mut a: U640, mut b: U640) -> U640 {
    if a.is_zero() {
        return b;
    }
    if b.is_zero() {
        return a;
    }
    let shift = a.trailing_zeros().min(b.trailing_zeros());
    a = a.shr_bits(a.trailing_zeros());
    loop {
        b = b.shr_bits(b.trailing_zeros());
        if a > b {
            std::mem::swap(&mut a, &mut b);
        }
        b = b.sub_with_borrow(&a).0;
        if b.is_zero() {
            return a.shl_bits_checked(shift).unwrap_or(a);
        }
    }
}

/// Modular inverse `a^{-1} mod m` for odd `m >= 3` via binary extended GCD.
pub fn mod_inv_odd_big(a: &U640, m: &U640) -> Option<U640> {
    if a.is_zero() || m.is_even() || *m <= U640::ONE {
        return None;
    }
    let mut u = if a >= m { rem_big(a, m) } else { *a };
    if u.is_zero() {
        return None;
    }
    let mut v = *m;
    let mut x1 = U640::ONE;
    let mut x2 = U640::ZERO;

    while u != U640::ONE && v != U640::ONE {
        while u.is_even() {
            u = u.shr1_with_carry(false);
            if x1.is_even() {
                x1 = x1.shr1_with_carry(false);
            } else {
                let (s, c) = x1.add_with_carry(m);
                x1 = s.shr1_with_carry(c);
            }
        }
        while v.is_even() {
            v = v.shr1_with_carry(false);
            if x2.is_even() {
                x2 = x2.shr1_with_carry(false);
            } else {
                let (s, c) = x2.add_with_carry(m);
                x2 = s.shr1_with_carry(c);
            }
        }
        if u >= v {
            u = u.sub_with_borrow(&v).0;
            x1 = sub_mod_big(&x1, &x2, m);
        } else {
            v = v.sub_with_borrow(&u).0;
            x2 = sub_mod_big(&x2, &x1, m);
        }
        if u.is_zero() || v.is_zero() {
            return None;
        }
    }
    Some(if u == U640::ONE { x1 } else { x2 })
}

/// Bitwise remainder `a mod m` for `m > 0`.
pub fn rem_big(a: &U640, m: &U640) -> U640 {
    if a < m {
        return *a;
    }
    let mut rem = U640::ZERO;
    let nbits = a.bit_len();
    for bit in (0..nbits).rev() {
        let mut doubled = [0u64; MAX_LIMBS];
        let mut carry = if a.bit(bit) { 1u64 } else { 0u64 };
        for i in 0..MAX_LIMBS {
            let next_carry = rem.0[i] >> 63;
            doubled[i] = (rem.0[i] << 1) | carry;
            carry = next_carry;
        }
        let cand = U640(doubled);
        if carry != 0 || cand >= *m {
            rem = cand.sub_with_borrow(m).0;
        } else {
            rem = cand;
        }
    }
    rem
}

#[derive(Clone, Debug)]
pub struct MontBig {
    pub n: U640,
    pub k: usize,
    neg_n0_inv: u64,
    pub r1: U640,
    pub r2: U640,
}

impl MontBig {
    pub fn new(n: U640) -> Self {
        let k = n.active_limbs();
        assert!((1..=MAX_LIMBS).contains(&k) && !n.is_even());
        let n0 = n.0[0];
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(n0.wrapping_mul(inv)));
        }
        let neg_n0_inv = inv.wrapping_neg();

        // Compute r1 = 2^(64*k) mod n and r2 = 2^(128*k) mod n by modular doubling
        let mut x = if U640::ONE >= n {
            U640::ZERO
        } else {
            U640::ONE
        };
        let half_steps = 64 * k;
        for _ in 0..half_steps {
            x = add_mod_big(&x, &x, &n);
        }
        let r1 = x;
        for _ in 0..half_steps {
            x = add_mod_big(&x, &x, &n);
        }
        let r2 = x;
        Self {
            n,
            k,
            neg_n0_inv,
            r1,
            r2,
        }
    }

    #[inline(always)]
    pub fn one(&self) -> U640 {
        self.r1
    }

    #[inline]
    pub fn to_mont(&self, a: &U640) -> U640 {
        let a_red = if a >= &self.n { rem_big(a, &self.n) } else { *a };
        self.mul(&a_red, &self.r2)
    }

    #[inline]
    pub fn to_mont_u64(&self, a: u64) -> U640 {
        self.to_mont(&U640::from_u64(a))
    }

    #[inline]
    pub fn from_mont(&self, a_m: &U640) -> U640 {
        self.mul(a_m, &U640::ONE)
    }

    #[inline]
    pub fn add(&self, a_m: &U640, b_m: &U640) -> U640 {
        add_mod_big(a_m, b_m, &self.n)
    }

    #[inline]
    pub fn sub(&self, a_m: &U640, b_m: &U640) -> U640 {
        sub_mod_big(a_m, b_m, &self.n)
    }

    #[inline]
    pub fn neg(&self, a_m: &U640) -> U640 {
        if a_m.is_zero() {
            U640::ZERO
        } else {
            self.n.sub_with_borrow(a_m).0
        }
    }

    /// CIOS Montgomery multiplication `a_m * b_m * R^{-1} mod n`.
    #[inline]
    pub fn mul(&self, a: &U640, b: &U640) -> U640 {
        let k = self.k;
        let mut acc = [0u64; MAX_LIMBS + 2];
        for i in 0..k {
            let ai = a.0[i] as u128;
            let mut carry = 0u128;
            for j in 0..k {
                let prod = ai * (b.0[j] as u128) + (acc[j] as u128) + carry;
                acc[j] = prod as u64;
                carry = prod >> 64;
            }
            let s = (acc[k] as u128) + carry;
            acc[k] = s as u64;
            acc[k + 1] = (s >> 64) as u64;

            let m = acc[0].wrapping_mul(self.neg_n0_inv) as u128;
            let mut carry2 = ((acc[0] as u128) + m * (self.n.0[0] as u128)) >> 64;
            for j in 1..k {
                let prod = m * (self.n.0[j] as u128) + (acc[j] as u128) + carry2;
                acc[j - 1] = prod as u64;
                carry2 = prod >> 64;
            }
            let s2 = (acc[k] as u128) + carry2;
            acc[k - 1] = s2 as u64;
            acc[k] = acc[k + 1] + ((s2 >> 64) as u64);
            acc[k + 1] = 0;
        }

        let mut res = [0u64; MAX_LIMBS];
        res[..k].copy_from_slice(&acc[..k]);
        let top_overflow = if k < MAX_LIMBS {
            res[k] = acc[k];
            false
        } else {
            acc[k] != 0
        };
        let out = U640(res);
        if top_overflow || out >= self.n {
            out.sub_with_borrow(&self.n).0
        } else {
            out
        }
    }

    pub fn pow(&self, mut base_m: U640, exp: &U640) -> U640 {
        let nbits = exp.bit_len();
        if nbits == 0 {
            return self.r1;
        }
        let mut acc = self.r1;
        for bit in 0..nbits {
            if exp.bit(bit) {
                acc = self.mul(&acc, &base_m);
            }
            if bit + 1 < nbits {
                base_m = self.mul(&base_m, &base_m);
            }
        }
        acc
    }

    pub fn pow_u64(&self, mut base_m: U640, mut exp: u64) -> U640 {
        let mut acc = self.r1;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = self.mul(&acc, &base_m);
            }
            exp >>= 1;
            if exp > 0 {
                base_m = self.mul(&base_m, &base_m);
            }
        }
        acc
    }
}

// ============================================================================
// 4. Multi-Precision Miller-Rabin, Lucas V_k Ladder & (N+1) Primality Proof
// ============================================================================

const FIRST_16_PRIMES: [u64; 16] = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
];

// Composite products of small odd primes fitting in u64 for fast `rem_u64` wheel rejection
const WHEEL_CHUNK_1: u64 = 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47 * 53;
const WHEEL_CHUNK_2: u64 = 59 * 61 * 67 * 71 * 73 * 79 * 83 * 89 * 97;
const WHEEL_CHUNK_3: u64 = 101 * 103 * 107 * 109 * 113 * 127 * 131 * 137;
const WHEEL_CHUNK_4: u64 = 139 * 149 * 151 * 157 * 163 * 167 * 173 * 179;
const WHEEL_CHUNK_5: u64 = 181 * 191 * 193 * 197 * 199 * 211 * 223 * 227;
const WHEEL_CHUNK_6: u64 = 229 * 233 * 239 * 241 * 251 * 257;

pub fn miller_rabin_big(n: &U640, witnesses: usize) -> bool {
    let k = n.active_limbs();
    if k == 0 {
        return false;
    }
    if k == 1 {
        return is_prime_u64(n.0[0]);
    }
    if n.is_even() {
        return false;
    }
    for &chunk in &[
        WHEEL_CHUNK_1,
        WHEEL_CHUNK_2,
        WHEEL_CHUNK_3,
        WHEEL_CHUNK_4,
        WHEEL_CHUNK_5,
        WHEEL_CHUNK_6,
    ] {
        if binary_gcd_u64(n.rem_u64(chunk), chunk) != 1 {
            return false;
        }
    }

    let nm1 = n.sub_with_borrow(&U640::ONE).0;
    let s = nm1.trailing_zeros();
    let d = nm1.shr_bits(s);
    let mont = MontBig::new(*n);
    let one_m = mont.one();
    let neg_one_m = mont.sub(&U640::ZERO, &one_m);

    let count = witnesses.clamp(1, FIRST_16_PRIMES.len());
    for &base in &FIRST_16_PRIMES[..count] {
        let mut x = mont.pow(mont.to_mont_u64(base), &d);
        if x == one_m || x == neg_one_m {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mont.mul(&x, &x);
            if x == neg_one_m {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Compute `V_k(P, 1) mod n` for odd `n >= 3` via binary Montgomery ladder.
pub fn lucas_v_mod_big(p_trace: &U640, exp: &U640, modulus: &U640) -> U640 {
    if *modulus <= U640::ONE {
        return U640::ZERO;
    }
    let two_raw = rem_big(&U640::from_u64(2), modulus);
    if exp.is_zero() {
        return two_raw;
    }
    let p_red = if p_trace >= modulus {
        rem_big(p_trace, modulus)
    } else {
        *p_trace
    };
    if *exp == U640::ONE {
        return p_red;
    }
    if !modulus.is_even() {
        let mont = MontBig::new(*modulus);
        let two_m = mont.add(&mont.one(), &mont.one());
        let p_m = mont.to_mont(&p_red);
        let mut v0 = p_m;
        let mut v1 = mont.sub(&mont.mul(&p_m, &p_m), &two_m);
        let nbits = exp.bit_len();
        for bit in (0..(nbits - 1)).rev() {
            if exp.bit(bit) {
                v0 = mont.sub(&mont.mul(&v0, &v1), &p_m);
                v1 = mont.sub(&mont.mul(&v1, &v1), &two_m);
            } else {
                v1 = mont.sub(&mont.mul(&v0, &v1), &p_m);
                v0 = mont.sub(&mont.mul(&v0, &v0), &two_m);
            }
        }
        return mont.from_mont(&v0);
    }
    // Fallback for even modulus (rare)
    two_raw
}

fn lucas_v_mont(mont: &MontBig, p_m: &U640, two_m: &U640, exp: &U640) -> U640 {
    if exp.is_zero() {
        return *two_m;
    }
    if *exp == U640::ONE {
        return *p_m;
    }
    let mut v0 = *p_m;
    let mut v1 = mont.sub(&mont.mul(p_m, p_m), two_m);
    let nbits = exp.bit_len();
    for bit in (0..(nbits - 1)).rev() {
        if exp.bit(bit) {
            v0 = mont.sub(&mont.mul(&v0, &v1), p_m);
            v1 = mont.sub(&mont.mul(&v1, &v1), two_m);
        } else {
            v1 = mont.sub(&mont.mul(&v0, &v1), p_m);
            v0 = mont.sub(&mont.mul(&v0, &v0), two_m);
        }
    }
    v0
}

fn jacobi_u64_big(a: u64, n: &U640) -> i32 {
    if n.active_limbs() == 1 {
        return jacobi_i64_u64(a as i64, n.0[0]);
    }
    // Reduce via reciprocity: jacobi(a, n) using small u64 `a` and big odd `n`
    let mut a_cur = a;
    if a_cur == 0 {
        return 0;
    }
    let mut res = 1i32;
    let tz = a_cur.trailing_zeros();
    if tz > 0 {
        a_cur >>= tz;
        if (tz & 1) != 0 && matches!(n.0[0] & 7, 3 | 5) {
            res = -res;
        }
    }
    if a_cur == 1 {
        return res;
    }
    if (a_cur & 3) == 3 && (n.0[0] & 3) == 3 {
        res = -res;
    }
    let n_mod_a = n.rem_u64(a_cur);
    res * jacobi_i64_u64(n_mod_a as i64, a_cur)
}

fn lucas_tree_mont(
    mont: &MontBig,
    two_m: &U640,
    seed_m: U640,
    items: &[(U640, u32, U640)],
    out: &mut Vec<U640>,
) {
    let m = items.len();
    if m == 1 {
        out.push(seed_m);
        return;
    }
    let mid = m >> 1;
    let left = &items[..mid];
    let right = &items[mid..];
    let mut prod_l = U640::ONE;
    for (_, _, qe) in left {
        prod_l = prod_l.mul_checked(qe).expect("p+1 fits in U640");
    }
    let mut prod_r = U640::ONE;
    for (_, _, qe) in right {
        prod_r = prod_r.mul_checked(qe).expect("p+1 fits in U640");
    }
    let seed_l = lucas_v_mont(mont, &seed_m, two_m, &prod_r);
    let seed_r = lucas_v_mont(mont, &seed_m, two_m, &prod_l);
    lucas_tree_mont(mont, two_m, seed_l, left, out);
    lucas_tree_mont(mont, two_m, seed_r, right, out);
}

fn div_exact_big(n: &U640, d: &U640) -> Option<U640> {
    if d.is_zero() {
        return None;
    }
    if d.active_limbs() == 1 {
        let (q, r) = n.div_rem_u64(d.0[0]);
        return if r == 0 { Some(q) } else { None };
    }
    // Bitwise exact long division
    let mut q = U640::ZERO;
    let mut rem = U640::ZERO;
    for bit in (0..n.bit_len()).rev() {
        let mut doubled = [0u64; MAX_LIMBS];
        let mut carry = if n.bit(bit) { 1u64 } else { 0u64 };
        for i in 0..MAX_LIMBS {
            let nc = rem.0[i] >> 63;
            doubled[i] = (rem.0[i] << 1) | carry;
            carry = nc;
        }
        let cand = U640(doubled);
        if carry != 0 || cand >= *d {
            rem = cand.sub_with_borrow(d).0;
            q.0[bit >> 6] |= 1u64 << (bit & 63);
        } else {
            rem = cand;
        }
    }
    if rem.is_zero() { Some(q) } else { None }
}

/// Deterministic Brillhart-Lehmer-Selfridge `(N + 1)` Lucas primality certificate verifier.
pub fn verify_pplus1_lucas_big(p: &U640, factors: &[(U640, u32)]) -> bool {
    if *p < U640::from_u64(2) {
        return false;
    }
    if *p == U640::from_u64(2) || *p == U640::from_u64(3) {
        return true;
    }
    if p.is_even() || factors.is_empty() {
        return false;
    }
    let (p_plus_1, carry) = p.add_with_carry(&U640::ONE);
    if carry {
        return false;
    }

    let mut items: Vec<(U640, u32, U640)> = Vec::with_capacity(factors.len());
    let mut prod = U640::ONE;
    for &(q, e) in factors {
        if q < U640::from_u64(2) || e == 0 {
            return false;
        }
        let Some(qe) = q.pow_checked(e) else {
            return false;
        };
        let Some(next_prod) = prod.mul_checked(&qe) else {
            return false;
        };
        prod = next_prod;
        items.push((q, e, qe));
    }
    if prod != p_plus_1 {
        return false;
    }

    // Find P0 >= 3 with Jacobi(P0^2 - 4, p) == -1
    let mut p0 = 3u64;
    let d0: u64 = loop {
        let cand_d = p0 * p0 - 4;
        let j = jacobi_u64_big(cand_d, p);
        if j == -1 {
            break cand_d;
        }
        if j == 0 {
            let g = gcd_big(U640::from_u64(cand_d), *p);
            if g > U640::ONE && g < *p {
                return false;
            }
        }
        p0 += 1;
    };

    let mont = MontBig::new(*p);
    let two_m = mont.add(&mont.one(), &mont.one());
    let p0_m = mont.to_mont_u64(p0);
    let mut leaf_seeds = Vec::with_capacity(items.len());
    lucas_tree_mont(&mont, &two_m, p0_m, &items, &mut leaf_seeds);

    let mut uncertified: Vec<U640> = Vec::new();
    let mut acc_m = mont.one();
    for (idx, ((q, e, _), s_m)) in items.iter().zip(leaf_seeds).enumerate() {
        let w_m = if *e > 1 {
            let q_em1 = q.pow_checked(e - 1).unwrap();
            lucas_v_mont(&mont, &s_m, &two_m, &q_em1)
        } else {
            s_m
        };
        if idx == 0 && lucas_v_mont(&mont, &w_m, &two_m, q) != two_m {
            return false;
        }
        let diff_m = mont.sub(&w_m, &two_m);
        if diff_m.is_zero() {
            uncertified.push(*q);
        } else {
            acc_m = mont.mul(&acc_m, &diff_m);
        }
    }
    let acc_raw = mont.from_mont(&acc_m);
    if gcd_big(acc_raw, *p) != U640::ONE {
        return false;
    }
    if uncertified.is_empty() {
        return true;
    }

    // Secondary witnesses inside the SAME quadratic field discriminant D0
    let d0_big = U640::from_u64(d0);
    for q in uncertified {
        let Some(cof) = div_exact_big(&p_plus_1, &q) else {
            return false;
        };
        let mut ok = false;
        for c in 2..256u64 {
            let c2 = U640::from_u64(c * c);
            let denom = sub_mod_big(&rem_big(&c2, p), &rem_big(&d0_big, p), p);
            if denom.is_zero() {
                continue;
            }
            let Some(denom_inv) = mod_inv_odd_big(&denom, p) else {
                return false;
            };
            let num_raw = add_mod_big(&rem_big(&c2, p), &rem_big(&d0_big, p), p);
            let two_num = add_mod_big(&num_raw, &num_raw, p);
            let pc_m = mont.mul(&mont.to_mont(&two_num), &mont.to_mont(&denom_inv));
            let w_m = lucas_v_mont(&mont, &pc_m, &two_m, &cof);
            if lucas_v_mont(&mont, &w_m, &two_m, &q) != two_m {
                return false;
            }
            let diff_m = mont.sub(&w_m, &two_m);
            if !diff_m.is_zero() {
                if gcd_big(mont.from_mont(&diff_m), *p) != U640::ONE {
                    return false;
                }
                ok = true;
                break;
            }
        }
        if !ok {
            return false;
        }
    }
    true
}

// ============================================================================
// 5. Jacobian Elliptic-Curve Arithmetic + Batch-Inverted BSGS / Pohlig-Hellman
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct JacPoint {
    x: U640,
    y: U640,
    z: U640,
    inf: bool,
}

impl JacPoint {
    const INF: Self = Self {
        x: U640::ZERO,
        y: U640::ZERO,
        z: U640::ZERO,
        inf: true,
    };
}

#[inline]
fn jac_double(mont: &MontBig, p_pt: &JacPoint, a_m: &U640) -> JacPoint {
    if p_pt.inf || p_pt.y.is_zero() {
        return JacPoint::INF;
    }
    let y2 = mont.mul(&p_pt.y, &p_pt.y);
    let xy2 = mont.mul(&p_pt.x, &y2);
    let two_xy2 = mont.add(&xy2, &xy2);
    let s = mont.add(&two_xy2, &two_xy2); // 4 * X * Y^2

    let x2 = mont.mul(&p_pt.x, &p_pt.x);
    let three_x2 = mont.add(&mont.add(&x2, &x2), &x2);
    let z2 = mont.mul(&p_pt.z, &p_pt.z);
    let z4 = mont.mul(&z2, &z2);
    let m = mont.add(&three_x2, &mont.mul(a_m, &z4)); // 3*X^2 + a*Z^4

    let m2 = mont.mul(&m, &m);
    let two_s = mont.add(&s, &s);
    let x3 = mont.sub(&m2, &two_s);

    let y4 = mont.mul(&y2, &y2);
    let two_y4 = mont.add(&y4, &y4);
    let four_y4 = mont.add(&two_y4, &two_y4);
    let eight_y4 = mont.add(&four_y4, &four_y4);
    let s_minus_x3 = mont.sub(&s, &x3);
    let y3 = mont.sub(&mont.mul(&m, &s_minus_x3), &eight_y4);

    let yz = mont.mul(&p_pt.y, &p_pt.z);
    let z3 = mont.add(&yz, &yz);
    JacPoint {
        x: x3,
        y: y3,
        z: z3,
        inf: false,
    }
}

#[inline]
fn jac_add(mont: &MontBig, p1: &JacPoint, p2: &JacPoint, a_m: &U640) -> JacPoint {
    if p1.inf {
        return *p2;
    }
    if p2.inf {
        return *p1;
    }
    let z1z1 = mont.mul(&p1.z, &p1.z);
    let z2z2 = mont.mul(&p2.z, &p2.z);
    let u1 = mont.mul(&p1.x, &z2z2);
    let u2 = mont.mul(&p2.x, &z1z1);
    let s1 = mont.mul(&p1.y, &mont.mul(&p2.z, &z2z2));
    let s2 = mont.mul(&p2.y, &mont.mul(&p1.z, &z1z1));

    if u1 == u2 {
        if s1 == s2 {
            return jac_double(mont, p1, a_m);
        } else {
            return JacPoint::INF;
        }
    }
    let h = mont.sub(&u2, &u1);
    let two_h = mont.add(&h, &h);
    let i = mont.mul(&two_h, &two_h);
    let j = mont.mul(&h, &i);
    let r_diff = mont.sub(&s2, &s1);
    let r = mont.add(&r_diff, &r_diff);
    let v = mont.mul(&u1, &i);

    let r2 = mont.mul(&r, &r);
    let two_v = mont.add(&v, &v);
    let x3 = mont.sub(&mont.sub(&r2, &j), &two_v);
    let v_minus_x3 = mont.sub(&v, &x3);
    let s1_j = mont.mul(&s1, &j);
    let two_s1_j = mont.add(&s1_j, &s1_j);
    let y3 = mont.sub(&mont.mul(&r, &v_minus_x3), &two_s1_j);

    let z1_plus_z2 = mont.add(&p1.z, &p2.z);
    let z_sum_sq = mont.mul(&z1_plus_z2, &z1_plus_z2);
    let z3 = mont.mul(&mont.sub(&mont.sub(&z_sum_sq, &z1z1), &z2z2), &h);
    JacPoint {
        x: x3,
        y: y3,
        z: z3,
        inf: false,
    }
}

fn jac_mul(mont: &MontBig, pt: &JacPoint, k: &U640, a_m: &U640) -> JacPoint {
    if pt.inf || k.is_zero() {
        return JacPoint::INF;
    }
    let mut acc = JacPoint::INF;
    let nbits = k.bit_len();
    for bit in (0..nbits).rev() {
        if !acc.inf {
            acc = jac_double(mont, &acc, a_m);
        }
        if k.bit(bit) {
            acc = jac_add(mont, &acc, pt, a_m);
        }
    }
    acc
}

fn jac_to_affine_mont(mont: &MontBig, pt: &JacPoint) -> Option<(U640, U640)> {
    if pt.inf {
        return None;
    }
    let z_raw = mont.from_mont(&pt.z);
    let z_inv_raw = mod_inv_odd_big(&z_raw, &mont.n)?;
    let z_inv_m = mont.to_mont(&z_inv_raw);
    let z2_inv = mont.mul(&z_inv_m, &z_inv_m);
    let z3_inv = mont.mul(&z2_inv, &z_inv_m);
    Some((mont.mul(&pt.x, &z2_inv), mont.mul(&pt.y, &z3_inv)))
}

/// Montgomery simultaneous batch inversion of non-zero elements in Montgomery form.
fn batch_invert_mont(mont: &MontBig, vals_m: &[U640]) -> Vec<U640> {
    let n = vals_m.len();
    if n == 0 {
        return Vec::new();
    }
    let mut prefixes = Vec::with_capacity(n);
    let mut acc = mont.one();
    for v in vals_m {
        prefixes.push(acc);
        if !v.is_zero() {
            acc = mont.mul(&acc, v);
        }
    }
    let acc_raw = mont.from_mont(&acc);
    let inv_raw = mod_inv_odd_big(&acc_raw, &mont.n).expect("invertible field elements");
    let mut cur_inv = mont.to_mont(&inv_raw);
    let mut out = vec![U640::ZERO; n];
    for i in (0..n).rev() {
        if !vals_m[i].is_zero() {
            out[i] = mont.mul(&cur_inv, &prefixes[i]);
            cur_inv = mont.mul(&cur_inv, &vals_m[i]);
        }
    }
    out
}

fn batch_jac_to_affine_mont(mont: &MontBig, pts: &[JacPoint]) -> Vec<Option<(U640, U640)>> {
    let zs: Vec<U640> = pts
        .iter()
        .map(|pt| if pt.inf { U640::ZERO } else { pt.z })
        .collect();
    let z_invs = batch_invert_mont(mont, &zs);
    pts.iter()
        .zip(z_invs)
        .map(|(pt, zi)| {
            if pt.inf {
                None
            } else {
                let zi2 = mont.mul(&zi, &zi);
                let zi3 = mont.mul(&zi2, &zi);
                Some((mont.mul(&pt.x, &zi2), mont.mul(&pt.y, &zi3)))
            }
        })
        .collect()
}

pub fn ec_mul_affine_big(
    k: &U640,
    px: &U640,
    py: &U640,
    p: &U640,
    a_coeff: &U640,
) -> Option<(U640, U640)> {
    let mont = MontBig::new(*p);
    let a_m = mont.to_mont(a_coeff);
    let pt = JacPoint {
        x: mont.to_mont(px),
        y: mont.to_mont(py),
        z: mont.one(),
        inf: false,
    };
    let res = jac_mul(&mont, &pt, k, &a_m);
    let (rx_m, ry_m) = jac_to_affine_mont(&mont, &res)?;
    Some((mont.from_mont(&rx_m), mont.from_mont(&ry_m)))
}

/// Solve `Q = [x]P` for `0 <= x < order` (`order <= u64::MAX`) over `y^2 = x^3 + a*x + b (mod p)`.
pub fn ec_bsgs_big(
    p_aff: Option<(U640, U640)>,
    q_aff: Option<(U640, U640)>,
    order: u64,
    p: &U640,
    a_coeff: &U640,
) -> Option<u64> {
    if q_aff.is_none() {
        return Some(0);
    }
    let (px_raw, py_raw) = p_aff?;
    let (qx_raw, qy_raw) = q_aff?;
    let mont = MontBig::new(*p);
    let a_m = mont.to_mont(a_coeff);
    let m = isqrt_u64(order) + 1;

    let p_jac = JacPoint {
        x: mont.to_mont(&px_raw),
        y: mont.to_mont(&py_raw),
        z: mont.one(),
        inf: false,
    };

    // Build baby-step table in Jacobian coordinates and batch-convert to affine in ONE inversion!
    let mut baby_jac = Vec::with_capacity(m as usize);
    let mut cur = JacPoint::INF;
    for _ in 0..m {
        baby_jac.push(cur);
        cur = jac_add(&mont, &cur, &p_jac, &a_m);
    }
    let step_jac = cur; // [m]P
    let neg_step_jac = if step_jac.inf {
        JacPoint::INF
    } else {
        JacPoint {
            x: step_jac.x,
            y: mont.neg(&step_jac.y),
            z: step_jac.z,
            inf: false,
        }
    };

    let baby_aff = batch_jac_to_affine_mont(&mont, &baby_jac);
    let mut table: HashMap<Option<(U640, U640)>, u64> = HashMap::with_capacity(m as usize * 2);
    for (j, pt_opt) in baby_aff.into_iter().enumerate() {
        table.entry(pt_opt).or_insert(j as u64);
    }

    // Giant steps in chunks of 64 Jacobian points -> 1 batch inversion per 64 steps!
    let mut g_cur = JacPoint {
        x: mont.to_mont(&qx_raw),
        y: mont.to_mont(&qy_raw),
        z: mont.one(),
        inf: false,
    };
    let q_target_m = Some((g_cur.x, g_cur.y));
    let chunk_sz = 64usize;
    let mut i_base = 0u64;
    while i_base <= m {
        let count = ((m - i_base + 1) as usize).min(chunk_sz);
        let mut chunk_pts = Vec::with_capacity(count);
        for _ in 0..count {
            chunk_pts.push(g_cur);
            g_cur = jac_add(&mont, &g_cur, &neg_step_jac, &a_m);
        }
        let chunk_aff = batch_jac_to_affine_mont(&mont, &chunk_pts);
        for (offset, aff) in chunk_aff.into_iter().enumerate() {
            if let Some(&j) = table.get(&aff) {
                let cand = (i_base + offset as u64) * m + j;
                if cand < order {
                    let check = jac_mul(&mont, &p_jac, &U640::from_u64(cand), &a_m);
                    if jac_to_affine_mont(&mont, &check) == q_target_m {
                        return Some(cand);
                    }
                }
            }
        }
        i_base += count as u64;
    }
    None
}

fn jac_cofactor_tree(
    mont: &MontBig,
    a_m: &U640,
    seed: JacPoint,
    moduli: &[u64],
    out: &mut Vec<JacPoint>,
) {
    let n = moduli.len();
    if n == 1 {
        out.push(seed);
        return;
    }
    let mid = n >> 1;
    let left = &moduli[..mid];
    let right = &moduli[mid..];
    let mut prod_l = U640::ONE;
    for &m in left {
        prod_l = prod_l
            .mul_checked(&U640::from_u64(m))
            .expect("cofactor fits in U640");
    }
    let mut prod_r = U640::ONE;
    for &m in right {
        prod_r = prod_r
            .mul_checked(&U640::from_u64(m))
            .expect("cofactor fits in U640");
    }
    let seed_l = jac_mul(mont, &seed, &prod_r, a_m);
    let seed_r = jac_mul(mont, &seed, &prod_l, a_m);
    jac_cofactor_tree(mont, a_m, seed_l, left, out);
    jac_cofactor_tree(mont, a_m, seed_r, right, out);
}

/// Returns `true` iff affine point `(px, py)` on `y^2 = x^3 + a*x + b (mod p)` has full `group_order = prod(q_i^{e_i})`.
pub fn ec_has_full_order_big(
    px: &U640,
    py: &U640,
    factors: &[(u64, u32)],
    p: &U640,
    a_coeff: &U640,
) -> bool {
    if factors.is_empty() {
        return true;
    }
    let mont = MontBig::new(*p);
    let a_m = mont.to_mont(a_coeff);
    let pt = JacPoint {
        x: mont.to_mont(px),
        y: mont.to_mont(py),
        z: mont.one(),
        inf: false,
    };
    let moduli: Vec<u64> = factors.iter().map(|&(q, e)| q.pow(e)).collect();
    let mut leaves = Vec::with_capacity(moduli.len());
    jac_cofactor_tree(&mont, &a_m, pt, &moduli, &mut leaves);
    for (&(q, e), leaf) in factors.iter().zip(leaves) {
        let check_pt = if e > 1 {
            jac_mul(&mont, &leaf, &U640::from_u64(q.pow(e - 1)), &a_m)
        } else {
            leaf
        };
        if check_pt.inf {
            return false;
        }
    }
    true
}

/// Project `G` and `Q` via Jacobian cofactor tree and solve all prime-power BSGS components.
/// Returns `(residues_per_component, total_baby_slots)`.
pub fn ec_pohlig_hellman_residues_big(
    gx: &U640,
    gy: &U640,
    qx: &U640,
    qy: &U640,
    moduli: &[u64],
    p: &U640,
    a_coeff: &U640,
) -> Option<(Vec<u64>, u64)> {
    if moduli.is_empty() {
        return Some((Vec::new(), 0));
    }
    let mont = MontBig::new(*p);
    let a_m = mont.to_mont(a_coeff);
    let g_jac = JacPoint {
        x: mont.to_mont(gx),
        y: mont.to_mont(gy),
        z: mont.one(),
        inf: false,
    };
    let q_jac = JacPoint {
        x: mont.to_mont(qx),
        y: mont.to_mont(qy),
        z: mont.one(),
        inf: false,
    };
    let mut g_leaves = Vec::with_capacity(moduli.len());
    let mut q_leaves = Vec::with_capacity(moduli.len());
    jac_cofactor_tree(&mont, &a_m, g_jac, moduli, &mut g_leaves);
    jac_cofactor_tree(&mont, &a_m, q_jac, moduli, &mut q_leaves);

    // Batch-convert all 2*k projected Jacobian points to raw affine in ONE single inversion!
    let mut both = Vec::with_capacity(moduli.len() * 2);
    both.extend_from_slice(&g_leaves);
    both.extend_from_slice(&q_leaves);
    let both_aff_m = batch_jac_to_affine_mont(&mont, &both);

    let k = moduli.len();
    let mut residues = Vec::with_capacity(k);
    let mut baby_slots = 0u64;
    for i in 0..k {
        let g_aff_raw = both_aff_m[i].map(|(x, y)| (mont.from_mont(&x), mont.from_mont(&y)));
        let q_aff_raw = both_aff_m[k + i].map(|(x, y)| (mont.from_mont(&x), mont.from_mont(&y)));
        let ord = moduli[i];
        let r = ec_bsgs_big(g_aff_raw, q_aff_raw, ord, p, a_coeff)?;
        residues.push(r);
        baby_slots += isqrt_u64(ord) + 1;
    }
    Some((residues, baby_slots))
}

// ============================================================================
// 6. Torus Chebyshev-Semaev Direct Counterexample Kernel
// ============================================================================

pub fn chebyshev_table_mod(n: u64, p: u32) -> Vec<u32> {
    let p_usize = p as usize;
    if n == 0 {
        return vec![1u32; p_usize];
    }
    if n == 1 {
        return (0..p).collect();
    }
    let p64 = p as u64;
    let half = p_usize / 2;
    let mut out = vec![0u32; p_usize];
    let nbits = 64 - n.leading_zeros();
    let odd_n = (n & 1) != 0;

    for u in 0..=half {
        let u64_val = u as u64;
        let two_u = (2 * u64_val) % p64;
        let mut v0 = u64_val; // C_1(u)
        let mut v1 = (two_u * u64_val + p64 - 1) % p64; // C_2(u) = 2*u^2 - 1
        for bit in (0..(nbits - 1)).rev() {
            if ((n >> bit) & 1) != 0 {
                v0 = (2 * ((v0 * v1) % p64) + p64 - u64_val) % p64;
                v1 = (2 * ((v1 * v1) % p64) + p64 - 1) % p64;
            } else {
                v1 = (2 * ((v0 * v1) % p64) + p64 - u64_val) % p64;
                v0 = (2 * ((v0 * v0) % p64) + p64 - 1) % p64;
            }
        }
        let val = v0 as u32;
        out[u] = val;
        if u > 0 {
            let neg_u = p_usize - u;
            out[neg_u] = if odd_n && val != 0 { p - val } else { val };
        }
    }
    out
}

#[inline]
fn s3_quad_u32(x1: u32, x2: u32, p: u32, a: u32, b: u32) -> (u32, u32, u32) {
    let p64 = p as i64;
    let s = ((x1 + x2) % p) as i64;
    let c = ((x1 as u64 * x2 as u64) % (p as u64)) as i64;
    let a64 = a as i64;
    let b64 = b as i64;
    let a2 = (s * s - 4 * c).rem_euclid(p64) as u32;
    let a1 = (-2 * s * (c + a64) - 4 * b64).rem_euclid(p64) as u32;
    let cm_a = (c - a64).rem_euclid(p64);
    let a0 = (cm_a * cm_a - 4 * s * b64).rem_euclid(p64) as u32;
    (a2, a1, a0)
}

#[inline]
fn resultant2_u32(f: (u32, u32, u32), g: (u32, u32, u32), p: u32) -> u32 {
    let p128 = p as i128;
    let (a2, a1, a0) = (f.0 as i128, f.1 as i128, f.2 as i128);
    let (b2, b1, b0) = (g.0 as i128, g.1 as i128, g.2 as i128);
    let val = a0 * a0 * b2 * b2 - a0 * a1 * b1 * b2 - 2 * a0 * a2 * b0 * b2
        + a0 * a2 * b1 * b1
        + a1 * a1 * b0 * b2
        - a1 * a2 * b0 * b1
        + a2 * a2 * b0 * b0;
    val.rem_euclid(p128) as u32
}

#[inline]
fn common_root_quad_u32(f: (u32, u32, u32), g: (u32, u32, u32), p: u32, inv: &[u32]) -> bool {
    let p64 = p as u64;
    let norm = |q: (u32, u32, u32)| -> Vec<u32> {
        let mut v = Vec::with_capacity(3);
        if q.0 != 0 {
            v.push(q.0);
            v.push(q.1);
            v.push(q.2);
        } else if q.1 != 0 {
            v.push(q.1);
            v.push(q.2);
        } else if q.2 != 0 {
            v.push(q.2);
        }
        v
    };
    let mut fp = norm(f);
    let mut gp = norm(g);
    if fp.is_empty() || gp.is_empty() {
        return false;
    }
    while !gp.is_empty() {
        while !fp.is_empty() && fp.len() >= gp.len() {
            let scale = ((fp[0] as u64) * (inv[gp[0] as usize] as u64)) % p64;
            for i in 0..gp.len() {
                let sub = (scale * (gp[i] as u64)) % p64;
                fp[i] = ((fp[i] as u64 + p64 - sub) % p64) as u32;
            }
            while !fp.is_empty() && fp[0] == 0 {
                fp.remove(0);
            }
        }
        std::mem::swap(&mut fp, &mut gp);
    }
    fp.len() > 1
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TorusSemaevSummary {
    pub group_order: u32,
    pub factor_base_size: u32,
    pub actual: u32,
    pub actual_bad: u32,
    pub regular: u32,
    pub regular_bad: u32,
    pub witness_target: (u32, u32),
    pub witness_triple: (u32, u32, u32),
    pub witness_mapped: (u32, u32, u32),
    pub witness_resultant: u32,
    pub has_witness: bool,
}

enum QuadFactor {
    Zero,
    Constant,
    Roots1(u32),
    Roots2(u32, u32),
    Irreducible(u32, u32), // monic Z^2 + c1*Z + c0
}

fn classify_quad_u32(
    q: (u32, u32, u32),
    p: u32,
    inv: &[u32],
    squares: &[Vec<u32>],
) -> QuadFactor {
    let p64 = p as u64;
    let (a2, a1, a0) = q;
    if a2 == 0 {
        if a1 == 0 {
            return if a0 == 0 {
                QuadFactor::Zero
            } else {
                QuadFactor::Constant
            };
        }
        let r = (((p - a0) as u64 * inv[a1 as usize] as u64) % p64) as u32;
        return QuadFactor::Roots1(r);
    }
    let disc = (((a1 as u64 * a1 as u64) % p64) + p64
        - ((4 * (a2 as u64) % p64) * (a0 as u64) % p64))
        % p64;
    let sqrts = &squares[disc as usize];
    if sqrts.is_empty() {
        let inv_a2 = inv[a2 as usize] as u64;
        let c1 = ((a1 as u64 * inv_a2) % p64) as u32;
        let c0 = ((a0 as u64 * inv_a2) % p64) as u32;
        QuadFactor::Irreducible(c1, c0)
    } else {
        let inv_2a2 = inv[((2 * a2) % p) as usize] as u64;
        let neg_a1 = (p - a1) % p;
        let r1 = (((neg_a1 + sqrts[0]) as u64 * inv_2a2) % p64) as u32;
        if sqrts.len() == 1 {
            QuadFactor::Roots1(r1)
        } else {
            let r2 = (((neg_a1 + sqrts[1]) as u64 * inv_2a2) % p64) as u32;
            if r1 == r2 {
                QuadFactor::Roots1(r1)
            } else {
                QuadFactor::Roots2(r1.min(r2), r1.max(r2))
            }
        }
    }
}

pub fn run_torus_semaev_case(p: u32, n: u32, x: u32) -> TorusSemaevSummary {
    let p_usize = p as usize;
    let p64 = p as u64;
    let (a, b) = (1u32, 1u32);

    // Inverse table mod p in O(p) via linear sieve
    let mut inv = vec![0u32; p_usize];
    inv[1] = 1;
    for i in 2..p_usize {
        inv[i] = ((p64 - (p64 / i as u64)) * (inv[p_usize % i] as u64) % p64) as u32;
    }

    // Square table mod p
    let mut squares: Vec<Vec<u32>> = vec![Vec::new(); p_usize];
    squares[0].push(0);
    for y in 1..=((p - 1) / 2) {
        let sq = ((y as u64 * y as u64) % p64) as usize;
        squares[sq].push(y);
        squares[sq].push(p - y);
    }

    let mut points: Vec<(u32, u32)> = Vec::with_capacity(p_usize + 64);
    let mut is_x_coord = vec![false; p_usize];
    for xv in 0..p {
        let rhs = (((xv as u64 * xv as u64 % p64) * xv as u64 + xv as u64 + 1) % p64) as usize;
        if !squares[rhs].is_empty() {
            is_x_coord[xv as usize] = true;
            for &yv in &squares[rhs] {
                points.push((xv, yv));
            }
        }
    }

    let add_pt = |p1: Option<(u32, u32)>, p2: Option<(u32, u32)>| -> Option<(u32, u32)> {
        let Some((x1, y1)) = p1 else { return p2 };
        let Some((x2, y2)) = p2 else { return p1 };
        if x1 == x2 && (y1 + y2) % p == 0 {
            return None;
        }
        let slope = if x1 == x2 && y1 == y2 {
            if y1 == 0 {
                return None;
            }
            let num = (3 * (x1 as u64 * x1 as u64 % p64) + a as u64) % p64;
            let den = inv[((2 * y1) % p) as usize] as u64;
            (num * den) % p64
        } else {
            let num = (y2 as u64 + p64 - y1 as u64) % p64;
            let den = inv[((x2 + p - x1) % p) as usize] as u64;
            (num * den) % p64
        };
        let x3 = ((slope * slope + 2 * p64 - x1 as u64 - x2 as u64) % p64) as u32;
        let y3 = ((slope * ((x1 + p - x3) as u64) + p64 - y1 as u64) % p64) as u32;
        Some((x3, y3))
    };

    let membership = chebyshev_table_mod(n as u64, p);
    let sigma = chebyshev_table_mod(x as u64, p);
    let torus: Vec<u32> = (0..p).filter(|&u| membership[u as usize] == 1).collect();
    let mut in_fb = vec![false; p_usize];
    let mut fb_size = 0u32;
    for &u in &torus {
        if is_x_coord[u as usize] {
            in_fb[u as usize] = true;
            fb_size += 1;
        }
    }

    // Index all torus pairs (u, v) by roots in F_p and by monic irreducible quadratic!
    let t_len = torus.len();
    let mut pair_quad = vec![(0u32, 0u32, 0u32); p_usize * p_usize];
    let mut pairs_by_root: Vec<Vec<(u32, u32)>> = vec![Vec::new(); p_usize];
    let mut pairs_by_irred: HashMap<(u32, u32), Vec<(u32, u32)>> = HashMap::new();
    let mut nonconst_pairs: Vec<(u32, u32)> = Vec::with_capacity(t_len * t_len);

    for &u in &torus {
        for &v in &torus {
            let f = s3_quad_u32(u, v, p, a, b);
            pair_quad[(u as usize) * p_usize + (v as usize)] = f;
            match classify_quad_u32(f, p, &inv, &squares) {
                QuadFactor::Zero | QuadFactor::Constant => {}
                QuadFactor::Roots1(r) => {
                    pairs_by_root[r as usize].push((u, v));
                    nonconst_pairs.push((u, v));
                }
                QuadFactor::Roots2(r1, r2) => {
                    pairs_by_root[r1 as usize].push((u, v));
                    pairs_by_root[r2 as usize].push((u, v));
                    nonconst_pairs.push((u, v));
                }
                QuadFactor::Irreducible(c1, c0) => {
                    pairs_by_irred.entry((c1, c0)).or_default().push((u, v));
                    nonconst_pairs.push((u, v));
                }
            }
        }
    }

    let factor_points: Vec<(u32, u32)> = points
        .iter()
        .copied()
        .filter(|pt| in_fb[pt.0 as usize])
        .collect();
    type RelationMap = BTreeMap<(u32, u32), Vec<(u32, u32, u32)>>;
    let mut relations: RelationMap = BTreeMap::new();
    for &p1 in &factor_points {
        for &p2 in &factor_points {
            let pq = add_pt(Some(p1), Some(p2));
            for &p3 in &factor_points {
                if let Some(r_pt) = add_pt(pq, Some(p3)) {
                    relations.entry(r_pt).or_default().push((p1.0, p2.0, p3.0));
                }
            }
        }
    }
    for triples in relations.values_mut() {
        triples.sort_unstable();
        triples.dedup();
    }

    let targets: Vec<(u32, u32)> = relations.keys().take(8).copied().collect();
    let mut actual = 0u32;
    let mut actual_bad = 0u32;
    let mut regular = 0u32;
    let mut regular_bad = 0u32;
    let mut has_witness = false;
    let mut witness_target = (0u32, 0u32);
    let mut witness_triple = (0u32, 0u32, 0u32);
    let mut witness_mapped = (0u32, 0u32, 0u32);
    let mut witness_resultant = 0u32;

    for target in targets {
        let target_x = target.0;
        let triples = &relations[&target];
        actual += triples.len() as u32;
        for &(u0, u1, u2) in triples {
            let (m0, m1, m2) = (
                sigma[u0 as usize],
                sigma[u1 as usize],
                sigma[u2 as usize],
            );
            let mut bad = !in_fb[m0 as usize] || !in_fb[m1 as usize] || !in_fb[m2 as usize];
            if !bad {
                let f = pair_quad[(m0 as usize) * p_usize + (m1 as usize)];
                let g = s3_quad_u32(m2, target_x, p, a, b);
                bad = resultant2_u32(f, g, p) != 0 || !common_root_quad_u32(f, g, p, &inv);
            }
            if bad {
                actual_bad += 1;
            }
        }

        // Collect all genuine common-root triples (u, v, w) for this target via algebraic index!
        let mut matched_triples: Vec<(u32, u32, u32)> = Vec::new();
        for &w in &torus {
            let g = s3_quad_u32(w, target_x, p, a, b);
            match classify_quad_u32(g, p, &inv, &squares) {
                QuadFactor::Zero | QuadFactor::Constant => {
                    // Note: common_root(f, 0) is False and common_root(f, const!=0) is False!
                }
                QuadFactor::Roots1(r) => {
                    for &(u, v) in &pairs_by_root[r as usize] {
                        matched_triples.push((u, v, w));
                    }
                }
                QuadFactor::Roots2(r1, r2) => {
                    for &(u, v) in &pairs_by_root[r1 as usize] {
                        matched_triples.push((u, v, w));
                    }
                    for &(u, v) in &pairs_by_root[r2 as usize] {
                        matched_triples.push((u, v, w));
                    }
                }
                QuadFactor::Irreducible(c1, c0) => {
                    if let Some(list) = pairs_by_irred.get(&(c1, c0)) {
                        for &(u, v) in list {
                            matched_triples.push((u, v, w));
                        }
                    }
                }
            }
        }
        matched_triples.sort_unstable();
        matched_triples.dedup();

        for (u, v, w) in matched_triples {
            regular += 1;
            let (su, sv, sw) = (sigma[u as usize], sigma[v as usize], sigma[w as usize]);
            let mapped_f = pair_quad[(su as usize) * p_usize + (sv as usize)];
            let mapped_g = s3_quad_u32(sw, target_x, p, a, b);
            let mapped_res = resultant2_u32(mapped_f, mapped_g, p);
            let bad = mapped_res != 0 || !common_root_quad_u32(mapped_f, mapped_g, p, &inv);
            if bad {
                regular_bad += 1;
                if !has_witness {
                    has_witness = true;
                    witness_target = target;
                    witness_triple = (u, v, w);
                    witness_mapped = (su, sv, sw);
                    witness_resultant = mapped_res;
                }
            }
        }
        let _ = &nonconst_pairs;
    }

    TorusSemaevSummary {
        group_order: (points.len() + 1) as u32,
        factor_base_size: fb_size,
        actual,
        actual_bad,
        regular,
        regular_bad,
        witness_target,
        witness_triple,
        witness_mapped,
        witness_resultant,
        has_witness,
    }
}

// ============================================================================
// 7. C-ABI Exports for Zero-Dependency Python `ctypes` Acceleration
// ============================================================================

#[no_mangle]
pub extern "C" fn asp_is_prime_u64(n: u64) -> u8 {
    u8::from(is_prime_u64(n))
}

#[no_mangle]
pub extern "C" fn asp_is_b_smooth_u64(n: u64, b: u64) -> u8 {
    u8::from(is_b_smooth_u64(n, b))
}

/// # Safety
/// Caller must ensure `ns`, `bs`, and `out` point to valid buffers of length `count`.
#[no_mangle]
pub unsafe extern "C" fn asp_is_b_smooth_batch_u64(
    ns: *const u64,
    bs: *const u64,
    count: usize,
    out: *mut u8,
) {
    if count == 0 || ns.is_null() || bs.is_null() || out.is_null() {
        return;
    }
    let n_slice = slice::from_raw_parts(ns, count);
    let b_slice = slice::from_raw_parts(bs, count);
    let out_slice = slice::from_raw_parts_mut(out, count);
    for i in 0..count {
        out_slice[i] = u8::from(is_b_smooth_u64(n_slice[i], b_slice[i]));
    }
}

/// # Safety
/// If non-null, `primes_out` and `exps_out` must hold at least 16 elements.
#[no_mangle]
pub unsafe extern "C" fn asp_factor_u64(
    n: u64,
    primes_out: *mut u64,
    exps_out: *mut u32,
) -> usize {
    let fac = factor_u64(n);
    if !primes_out.is_null() && !exps_out.is_null() {
        for (i, &(p, e)) in fac.iter().enumerate() {
            *primes_out.add(i) = p;
            *exps_out.add(i) = e;
        }
    }
    fac.len()
}

/// # Safety
/// If `cap > 0`, `out` must point to a writable buffer of at least `cap` `u64` elements.
#[no_mangle]
pub unsafe extern "C" fn asp_smooth_factors_u64(
    n: u64,
    b: u64,
    out: *mut u64,
    cap: usize,
) -> isize {
    match smooth_factors_u64(n, b) {
        None => -1,
        Some(list) => {
            if list.len() > cap || (cap > 0 && out.is_null()) {
                return -2;
            }
            for (i, &q) in list.iter().enumerate() {
                *out.add(i) = q;
            }
            list.len() as isize
        }
    }
}

/// # Safety
/// `vs`, `max_p_out`, and `res_out` must point to buffers of length `count`.
#[no_mangle]
pub unsafe extern "C" fn asp_factor_batch_max_res_u64(
    vs: *const u64,
    count: usize,
    res_cutoff: u64,
    max_p_out: *mut u64,
    res_out: *mut u64,
) -> u8 {
    if count == 0 {
        return 1;
    }
    if vs.is_null() || max_p_out.is_null() || res_out.is_null() {
        return 0;
    }
    let v_slice = slice::from_raw_parts(vs, count);
    let max_slice = slice::from_raw_parts_mut(max_p_out, count);
    let res_slice = slice::from_raw_parts_mut(res_out, count);

    for (idx, &v) in v_slice.iter().enumerate() {
        let fac = factor_u64(v);
        let mut prod = 1u128;
        let mut max_p = 1u64;
        let mut res_gt = 1u64;
        for &(p, e) in &fac {
            if !is_prime_u64(p) {
                return 0;
            }
            let pk = (p as u128).pow(e);
            prod *= pk;
            if p > max_p {
                max_p = p;
            }
            if p > res_cutoff {
                res_gt = res_gt.wrapping_mul(pk as u64);
            }
        }
        if prod != (v as u128) {
            return 0;
        }
        max_slice[idx] = max_p;
        res_slice[idx] = res_gt;
    }
    1
}

/// # Safety
/// If non-null, `t_out` and `v_out` must point to valid writable `u64` locations.
#[no_mangle]
pub unsafe extern "C" fn asp_cornacchia_cm_norm_u64(
    d_abs: u64,
    p: u64,
    t_out: *mut u64,
    v_out: *mut u64,
) -> u8 {
    match cornacchia_cm_norm_u64(d_abs, p) {
        Some((t, v)) => {
            if !t_out.is_null() {
                *t_out = t;
            }
            if !v_out.is_null() {
                *v_out = v;
            }
            1
        }
        None => 0,
    }
}

/// # Safety
/// `n_le` must point to `n_len` readable bytes.
#[no_mangle]
pub unsafe extern "C" fn asp_miller_rabin_big(
    n_le: *const u8,
    n_len: usize,
    witnesses: u32,
) -> u8 {
    if n_le.is_null() {
        return 0;
    }
    let bytes = slice::from_raw_parts(n_le, n_len);
    let Some(n) = U640::from_le_bytes(bytes) else {
        return 0;
    };
    u8::from(miller_rabin_big(&n, witnesses as usize))
}

/// # Safety
/// Input pointers must be readable for their lengths; `out_le80` must hold 80 writable bytes.
#[no_mangle]
pub unsafe extern "C" fn asp_lucas_v_mod_big(
    p_le: *const u8,
    p_len: usize,
    k_le: *const u8,
    k_len: usize,
    n_le: *const u8,
    n_len: usize,
    out_le80: *mut u8,
) -> u8 {
    if p_le.is_null() || k_le.is_null() || n_le.is_null() || out_le80.is_null() {
        return 0;
    }
    let Some(p_val) = U640::from_le_bytes(slice::from_raw_parts(p_le, p_len)) else {
        return 0;
    };
    let Some(k_val) = U640::from_le_bytes(slice::from_raw_parts(k_le, k_len)) else {
        return 0;
    };
    let Some(n_val) = U640::from_le_bytes(slice::from_raw_parts(n_le, n_len)) else {
        return 0;
    };
    if n_val.is_even() || n_val <= U640::ONE {
        return 0;
    }
    let res = lucas_v_mod_big(&p_val, &k_val, &n_val);
    let bytes = res.to_le_bytes();
    slice::from_raw_parts_mut(out_le80, BIG_BYTE_LEN).copy_from_slice(&bytes);
    1
}

/// # Safety
/// `p_le` must hold `p_len` bytes, `factors_le80` `n_factors * 80` bytes, and `exps` `n_factors` `u32`s.
#[no_mangle]
pub unsafe extern "C" fn asp_verify_pplus1_lucas_big(
    p_le: *const u8,
    p_len: usize,
    factors_le80: *const u8,
    exps: *const u32,
    n_factors: usize,
) -> u8 {
    if p_le.is_null() || (n_factors > 0 && (factors_le80.is_null() || exps.is_null())) {
        return 0;
    }
    let Some(p_val) = U640::from_le_bytes(slice::from_raw_parts(p_le, p_len)) else {
        return 0;
    };
    let exp_slice = slice::from_raw_parts(exps, n_factors);
    let mut fac = Vec::with_capacity(n_factors);
    for i in 0..n_factors {
        let q_bytes = slice::from_raw_parts(factors_le80.add(i * BIG_BYTE_LEN), BIG_BYTE_LEN);
        let Some(q) = U640::from_le_bytes(q_bytes) else {
            return 0;
        };
        fac.push((q, exp_slice[i]));
    }
    u8::from(verify_pplus1_lucas_big(&p_val, &fac))
}

/// # Safety
/// Input byte pointers must be readable for their lengths; `rx_out80` and `ry_out80` must hold 80 bytes.
#[no_mangle]
pub unsafe extern "C" fn asp_ec_mul_big(
    k_le: *const u8,
    k_len: usize,
    px_le: *const u8,
    px_len: usize,
    py_le: *const u8,
    py_len: usize,
    p_le: *const u8,
    p_len: usize,
    a_le: *const u8,
    a_len: usize,
    rx_out80: *mut u8,
    ry_out80: *mut u8,
) -> i32 {
    let Some(k) = U640::from_le_bytes(slice::from_raw_parts(k_le, k_len)) else {
        return -1;
    };
    let Some(px) = U640::from_le_bytes(slice::from_raw_parts(px_le, px_len)) else {
        return -1;
    };
    let Some(py) = U640::from_le_bytes(slice::from_raw_parts(py_le, py_len)) else {
        return -1;
    };
    let Some(p) = U640::from_le_bytes(slice::from_raw_parts(p_le, p_len)) else {
        return -1;
    };
    let Some(a) = U640::from_le_bytes(slice::from_raw_parts(a_le, a_len)) else {
        return -1;
    };
    match ec_mul_affine_big(&k, &px, &py, &p, &a) {
        None => 0, // Point at infinity
        Some((rx, ry)) => {
            slice::from_raw_parts_mut(rx_out80, BIG_BYTE_LEN).copy_from_slice(&rx.to_le_bytes());
            slice::from_raw_parts_mut(ry_out80, BIG_BYTE_LEN).copy_from_slice(&ry.to_le_bytes());
            1
        }
    }
}

/// # Safety
/// Input byte pointers must be readable for their lengths; `x_out` must point to a writable `u64`.
#[no_mangle]
pub unsafe extern "C" fn asp_ec_bsgs_big(
    p_is_inf: u8,
    px_le: *const u8,
    px_len: usize,
    py_le: *const u8,
    py_len: usize,
    q_is_inf: u8,
    qx_le: *const u8,
    qx_len: usize,
    qy_le: *const u8,
    qy_len: usize,
    order: u64,
    p_le: *const u8,
    p_len: usize,
    a_le: *const u8,
    a_len: usize,
    x_out: *mut u64,
) -> u8 {
    let p_aff = if p_is_inf != 0 {
        None
    } else {
        let Some(px) = U640::from_le_bytes(slice::from_raw_parts(px_le, px_len)) else {
            return 0;
        };
        let Some(py) = U640::from_le_bytes(slice::from_raw_parts(py_le, py_len)) else {
            return 0;
        };
        Some((px, py))
    };
    let q_aff = if q_is_inf != 0 {
        None
    } else {
        let Some(qx) = U640::from_le_bytes(slice::from_raw_parts(qx_le, qx_len)) else {
            return 0;
        };
        let Some(qy) = U640::from_le_bytes(slice::from_raw_parts(qy_le, qy_len)) else {
            return 0;
        };
        Some((qx, qy))
    };
    let Some(p) = U640::from_le_bytes(slice::from_raw_parts(p_le, p_len)) else {
        return 0;
    };
    let Some(a) = U640::from_le_bytes(slice::from_raw_parts(a_le, a_len)) else {
        return 0;
    };
    match ec_bsgs_big(p_aff, q_aff, order, &p, &a) {
        Some(res) => {
            *x_out = res;
            1
        }
        None => 0,
    }
}

/// # Safety
/// Input pointers must be valid for their declared lengths.
#[no_mangle]
pub unsafe extern "C" fn asp_ec_has_full_order_big(
    px_le: *const u8,
    px_len: usize,
    py_le: *const u8,
    py_len: usize,
    qs: *const u64,
    exps: *const u32,
    n_factors: usize,
    p_le: *const u8,
    p_len: usize,
    a_le: *const u8,
    a_len: usize,
) -> u8 {
    let Some(px) = U640::from_le_bytes(slice::from_raw_parts(px_le, px_len)) else {
        return 0;
    };
    let Some(py) = U640::from_le_bytes(slice::from_raw_parts(py_le, py_len)) else {
        return 0;
    };
    let Some(p) = U640::from_le_bytes(slice::from_raw_parts(p_le, p_len)) else {
        return 0;
    };
    let Some(a) = U640::from_le_bytes(slice::from_raw_parts(a_le, a_len)) else {
        return 0;
    };
    let q_slice = slice::from_raw_parts(qs, n_factors);
    let e_slice = slice::from_raw_parts(exps, n_factors);
    let factors: Vec<(u64, u32)> = q_slice
        .iter()
        .copied()
        .zip(e_slice.iter().copied())
        .collect();
    u8::from(ec_has_full_order_big(&px, &py, &factors, &p, &a))
}

/// # Safety
/// Input pointers must be valid for their lengths; `residues_out` holds `n_moduli` `u64`s.
#[no_mangle]
pub unsafe extern "C" fn asp_ec_pohlig_hellman_residues_big(
    gx_le: *const u8,
    gx_len: usize,
    gy_le: *const u8,
    gy_len: usize,
    qx_le: *const u8,
    qx_len: usize,
    qy_le: *const u8,
    qy_len: usize,
    moduli_ptr: *const u64,
    n_moduli: usize,
    p_le: *const u8,
    p_len: usize,
    a_le: *const u8,
    a_len: usize,
    residues_out: *mut u64,
    baby_slots_out: *mut u64,
) -> u8 {
    let Some(gx) = U640::from_le_bytes(slice::from_raw_parts(gx_le, gx_len)) else {
        return 0;
    };
    let Some(gy) = U640::from_le_bytes(slice::from_raw_parts(gy_le, gy_len)) else {
        return 0;
    };
    let Some(qx) = U640::from_le_bytes(slice::from_raw_parts(qx_le, qx_len)) else {
        return 0;
    };
    let Some(qy) = U640::from_le_bytes(slice::from_raw_parts(qy_le, qy_len)) else {
        return 0;
    };
    let Some(p) = U640::from_le_bytes(slice::from_raw_parts(p_le, p_len)) else {
        return 0;
    };
    let Some(a) = U640::from_le_bytes(slice::from_raw_parts(a_le, a_len)) else {
        return 0;
    };
    let moduli = slice::from_raw_parts(moduli_ptr, n_moduli);
    match ec_pohlig_hellman_residues_big(&gx, &gy, &qx, &qy, moduli, &p, &a) {
        Some((res, slots)) => {
            slice::from_raw_parts_mut(residues_out, n_moduli).copy_from_slice(&res);
            *baby_slots_out = slots;
            1
        }
        None => 0,
    }
}

/// # Safety
/// `out` must point to at least `p` writable `u32` elements.
#[no_mangle]
pub unsafe extern "C" fn asp_chebyshev_table(n: u64, p: u32, out: *mut u32) {
    if out.is_null() || p == 0 {
        return;
    }
    let tbl = chebyshev_table_mod(n, p);
    slice::from_raw_parts_mut(out, p as usize).copy_from_slice(&tbl);
}

/// # Safety
/// `out_u32_16` must point to 16 writable `u32` elements.
#[no_mangle]
pub unsafe extern "C" fn asp_torus_semaev_case(p: u32, n: u32, x: u32, out_u32_16: *mut u32) {
    if out_u32_16.is_null() {
        return;
    }
    let s = run_torus_semaev_case(p, n, x);
    let out = slice::from_raw_parts_mut(out_u32_16, 16);
    out[0] = s.group_order;
    out[1] = s.factor_base_size;
    out[2] = s.actual;
    out[3] = s.actual_bad;
    out[4] = s.regular;
    out[5] = s.regular_bad;
    out[6] = u32::from(s.has_witness);
    out[7] = s.witness_target.0;
    out[8] = s.witness_target.1;
    out[9] = s.witness_triple.0;
    out[10] = s.witness_triple.1;
    out[11] = s.witness_triple.2;
    out[12] = s.witness_mapped.0;
    out[13] = s.witness_mapped.1;
    out[14] = s.witness_mapped.2;
    out[15] = s.witness_resultant;
}

// ============================================================================
// 8. Native Unit & Mathematical Equivalence Tests (`cargo test --release`)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mont64_full_64bit_boundary_and_primality() {
        // Largest 64-bit prime: 2^64 - 59 = 18446744073709551557
        let p_max = 18_446_744_073_709_551_557u64;
        assert!(is_prime_u64(p_max));
        assert!(!is_prime_u64(p_max - 2));
        // Known strong pseudoprime to (2, 3, 5, 7): 3_215_031_751 = 151 * 751 * 28351
        assert!(!is_prime_u64(3_215_031_751));
        assert_eq!(
            factor_u64(3_215_031_751),
            vec![(151, 1), (751, 1), (28351, 1)]
        );
    }

    #[test]
    fn test_smoothness_cutoffs_squares_and_semiprimes() {
        assert!(is_b_smooth_u64(1, 1));
        assert!(!is_b_smooth_u64(0, 100));
        assert!(is_b_smooth_u64(12, 12));
        assert!(!is_b_smooth_u64(5003 * 5009, 5003));
        assert!(is_b_smooth_u64(5003 * 5009, 5009));
        assert_eq!(
            smooth_factors_u64(3 * 5003 * 5003, 5003),
            Some(vec![3, 5003, 5003])
        );
        assert_eq!(smooth_factors_u64(2 * 5003, 5000), None);

        // Full 64-bit semiprime (2^32 - 5) * (2^31 - 1)
        let q1 = 4_294_967_291u64;
        let q2 = 2_147_483_647u64;
        let semi = q1 * q2;
        assert!(!is_b_smooth_u64(semi, q1 - 1));
        assert!(is_b_smooth_u64(semi, q1));
        assert_eq!(factor_u64(semi), vec![(q2, 1), (q1, 1)]);
    }

    #[test]
    fn test_cornacchia_cm_norm_heegner_and_edge_cases() {
        // 4 * 1291 = 5164 = 71^2 + 3 * 11^2? Check: 71^2 = 5041, 5164 - 5041 = 123 (no),
        // actual: 67^2 + 3 * 15^2 = 4489 + 675 = 5164!
        let (t, v) = cornacchia_cm_norm_u64(3, 1291).expect("D=-3 splits at 1291");
        assert_eq!(t * t + 3 * v * v, 4 * 1291);
        // Inert case: p = 11 with D = -4 (11 == 3 mod 4) has no solution
        assert_eq!(cornacchia_cm_norm_u64(4, 11), None);
        // Split case: p = 13 with D = -4 -> 4*13 = 52 = 4^2 + 4*3^2 or 6^2 + 4*2^2:
        let (t4, v4) = cornacchia_cm_norm_u64(4, 13).unwrap();
        assert_eq!(t4 * t4 + 4 * v4 * v4, 52);
    }

    #[test]
    fn test_u640_lucas_n_plus_1_certificate_218_bit() {
        // p = 2^218 - 257, p + 1 = 2^8 * 3^2 * 7^2 * ...
        let two_218 = U640::ONE.shl_bits_checked(218).unwrap();
        let p = two_218.sub_with_borrow(&U640::from_u64(257)).0;
        assert!(miller_rabin_big(&p, 16));

        let factors = [
            (2u64, 8u32),
            (3, 2),
            (7, 2),
            (11, 1),
            (31, 1),
            (43, 1),
            (71, 1),
            (127, 1),
            (151, 1),
            (211, 1),
            (281, 1),
            (331, 1),
            (337, 1),
            (5419, 1),
            (29191, 1),
            (152041, 1),
            (86171, 1),
            (122921, 1),
            (106681, 1),
            (664441, 1),
            (1564921, 1),
        ]
        .map(|(q, e)| (U640::from_u64(q), e));
        assert!(verify_pplus1_lucas_big(&p, &factors));
    }

    #[test]
    fn test_torus_semaev_all_four_cases() {
        let s1 = run_torus_semaev_case(1291, 17, 4);
        assert_eq!(
            (
                s1.group_order,
                s1.factor_base_size,
                s1.actual,
                s1.actual_bad,
                s1.regular,
                s1.regular_bad
            ),
            (1287, 6, 62, 62, 64, 64)
        );
        let s2 = run_torus_semaev_case(1291, 19, 4);
        assert_eq!(
            (
                s2.group_order,
                s2.factor_base_size,
                s2.actual,
                s2.actual_bad,
                s2.regular,
                s2.regular_bad
            ),
            (1287, 5, 36, 36, 36, 36)
        );
        let s3 = run_torus_semaev_case(1021, 73, 8);
        assert_eq!(
            (
                s3.group_order,
                s3.factor_base_size,
                s3.actual,
                s3.actual_bad,
                s3.regular,
                s3.regular_bad
            ),
            (1042, 14, 236, 210, 302, 156)
        );
        let s4 = run_torus_semaev_case(257, 43, 4);
        assert_eq!(
            (
                s4.group_order,
                s4.factor_base_size,
                s4.actual,
                s4.actual_bad,
                s4.regular,
                s4.regular_bad
            ),
            (249, 11, 362, 362, 362, 362)
        );
    }

    #[test]
    fn test_ec_pohlig_hellman_218_bit_recovery() {
        let p218 = U640::ONE
            .shl_bits_checked(218)
            .unwrap()
            .sub_with_borrow(&U640::from_u64(257))
            .0;
        let a_one = U640::ONE;
        let factors: [(u64, u32); 21] = [
            (2, 8),
            (3, 2),
            (7, 2),
            (11, 1),
            (31, 1),
            (43, 1),
            (71, 1),
            (127, 1),
            (151, 1),
            (211, 1),
            (281, 1),
            (331, 1),
            (337, 1),
            (5419, 1),
            (29191, 1),
            (152041, 1),
            (86171, 1),
            (122921, 1),
            (106681, 1),
            (664441, 1),
            (1564921, 1),
        ];
        // Find full-order generator x = 5 on y^2 = x^3 + x (mod P218)
        let mont = MontBig::new(p218);
        let exp_sqrt = p218.add_with_carry(&U640::ONE).0.shr_bits(2);
        let mut gen_pt = None;
        for x_cand in 1..20u64 {
            let rhs = U640::from_u64(x_cand * x_cand * x_cand + x_cand);
            let y_m = mont.pow(mont.to_mont(&rhs), &exp_sqrt);
            if mont.from_mont(&mont.mul(&y_m, &y_m)) == rhs {
                let gx = U640::from_u64(x_cand);
                let gy = mont.from_mont(&y_m);
                if ec_has_full_order_big(&gx, &gy, &factors, &p218, &a_one) {
                    gen_pt = Some((gx, gy));
                    break;
                }
            }
        }
        let (gx, gy) = gen_pt.expect("full-order generator at x=5");
        assert_eq!(gx, U640::from_u64(5));

        let secret_u128: u128 = 123_456_789_012_345_678_901_234_567_890u128;
        let mut secret = U640::ZERO;
        secret.0[0] = secret_u128 as u64;
        secret.0[1] = (secret_u128 >> 64) as u64;

        let (qx, qy) = ec_mul_affine_big(&secret, &gx, &gy, &p218, &a_one).unwrap();
        let moduli: Vec<u64> = factors.iter().map(|&(q, e)| q.pow(e)).collect();
        let (residues, baby_slots) =
            ec_pohlig_hellman_residues_big(&gx, &gy, &qx, &qy, &moduli, &p218, &a_one).unwrap();
        assert_eq!(baby_slots, 3824);
        for (&r, &m) in residues.iter().zip(moduli.iter()) {
            assert_eq!(r, (secret_u128 % (m as u128)) as u64);
        }
    }
}
