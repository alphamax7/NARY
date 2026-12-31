//! LLL and Coppersmith in Rust: a small big-integer type, the integer LLL, and the
//! least-significant-bit Coppersmith step — a port of `python/nary/coppersmith.py`.
//!
//! Everything is zero-dependency: `BigInt` is a signed little-endian limb vector with the
//! few operations the lattice needs (add, sub, mul, div, gcd, pow).  `lll` is Cohen's
//! integral formulation (`d_i = det Gram`, `lam = d·mu`), and `coppersmith_lsb` builds the
//! Howgrave-Graham lattice of `proof/04`, reduces it, and reads the root from the gcd of
//! the two shortest vectors.

use std::cmp::Ordering;

use crate::Factor;

// --------------------------------------------------------------------------- BigInt

/// A signed arbitrary-precision integer: sign + little-endian limbs, no trailing zeros.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct BigInt {
    neg: bool,
    mag: Vec<u64>,
}

fn norm(v: &mut Vec<u64>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn cmp_mag(a: &[u64], b: &[u64]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    Ordering::Equal
}

fn add_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n + 1);
    let mut carry = 0u128;
    for i in 0..n {
        let x = *a.get(i).unwrap_or(&0) as u128;
        let y = *b.get(i).unwrap_or(&0) as u128;
        let s = x + y + carry;
        out.push(s as u64);
        carry = s >> 64;
    }
    if carry != 0 {
        out.push(carry as u64);
    }
    out
}

/// `a - b` for magnitudes with `a >= b`.
fn sub_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = Vec::with_capacity(a.len());
    let mut borrow = 0i128;
    for i in 0..a.len() {
        let x = a[i] as i128;
        let y = *b.get(i).unwrap_or(&0) as i128;
        let d = x - y - borrow;
        if d < 0 {
            out.push((d + (1i128 << 64)) as u64);
            borrow = 1;
        } else {
            out.push(d as u64);
            borrow = 0;
        }
    }
    norm(&mut out);
    out
}

fn mul_mag(a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len()];
    for (i, &x) in a.iter().enumerate() {
        let mut carry = 0u128;
        for (j, &y) in b.iter().enumerate() {
            let cur = out[i + j] as u128 + x as u128 * y as u128 + carry;
            out[i + j] = cur as u64;
            carry = cur >> 64;
        }
        out[i + b.len()] = (out[i + b.len()] as u128 + carry) as u64;
    }
    norm(&mut out);
    out
}

/// Shift a magnitude left by `s` bits.
fn shl_bits(v: &[u64], s: u32) -> Vec<u64> {
    if s == 0 {
        let mut out = v.to_vec();
        norm(&mut out);
        return out;
    }
    let mut out = vec![0u64; v.len() + 1];
    let mut carry = 0u64;
    for i in 0..v.len() {
        out[i] = (v[i] << s) | carry;
        carry = v[i] >> (64 - s);
    }
    out[v.len()] = carry;
    norm(&mut out);
    out
}

/// Shift a magnitude right by `s` bits.
fn shr_bits(v: &[u64], s: u32) -> Vec<u64> {
    if s == 0 {
        let mut out = v.to_vec();
        norm(&mut out);
        return out;
    }
    let mut out = vec![0u64; v.len()];
    for i in 0..v.len() {
        let lo = if i + 1 < v.len() { v[i + 1] << (64 - s) } else { 0 };
        out[i] = (v[i] >> s) | lo;
    }
    norm(&mut out);
    out
}

/// Long division of magnitudes: `(quotient, remainder)`, Knuth's Algorithm D.
///
/// A single-limb divisor is a straight u128 pass; wider divisors normalise (shift the top
/// bit of the divisor into place), then estimate each quotient digit from the top two
/// limbs and correct it.  The bitwise shift-subtract loop is kept for the tests.
fn div_rem_mag(a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
    assert!(!b.is_empty(), "division by zero");
    if cmp_mag(a, b) == Ordering::Less {
        return (Vec::new(), a.to_vec());
    }
    if b.len() == 1 {
        let d = b[0] as u128;
        let mut q = vec![0u64; a.len()];
        let mut r: u128 = 0;
        for i in (0..a.len()).rev() {
            let cur = (r << 64) | a[i] as u128;
            q[i] = (cur / d) as u64;
            r = cur % d;
        }
        norm(&mut q);
        let mut rv = Vec::new();
        if r != 0 {
            rv.push(r as u64);
        }
        return (q, rv);
    }
    let m = b.len();
    let n = a.len() - m;
    let shift = b[m - 1].leading_zeros();
    let bn = shl_bits(b, shift);
    let mut an = shl_bits(a, shift);
    while an.len() < n + m + 1 {
        an.push(0);
    }
    let mut q = vec![0u64; n + 1];
    let btop = bn[m - 1] as u128;
    let bsecond = bn[m - 2] as u128;
    for j in (0..=n).rev() {
        let num = ((an[j + m] as u128) << 64) | an[j + m - 1] as u128;
        let mut qhat = num / btop;
        let mut rhat = num % btop;
        while qhat >= (1u128 << 64) || qhat * bsecond > (rhat << 64) + an[j + m - 2] as u128 {
            qhat -= 1;
            rhat += btop;
            if rhat >= (1u128 << 64) {
                break;
            }
        }
        let mut borrow: i128 = 0;
        for i in 0..m {
            let p = qhat * bn[i] as u128;
            let t = an[j + i] as i128 - (p as u64) as i128 - borrow;
            an[j + i] = t as u64;
            borrow = (p >> 64) as i128 - (t >> 64);
        }
        let t = an[j + m] as i128 - borrow;
        an[j + m] = t as u64;
        if t < 0 {
            qhat -= 1;
            let mut c: u128 = 0;
            for i in 0..m {
                let s2 = an[j + i] as u128 + bn[i] as u128 + c;
                an[j + i] = s2 as u64;
                c = s2 >> 64;
            }
            an[j + m] = (an[j + m] as u128 + c) as u64;
        }
        q[j] = qhat as u64;
    }
    norm(&mut q);
    let r = shr_bits(&an[..m], shift);
    (q, r)
}

impl BigInt {
    /// Zero.
    pub fn zero() -> BigInt {
        BigInt { neg: false, mag: Vec::new() }
    }

    /// From a `u64`.
    pub fn from_u64(x: u64) -> BigInt {
        let mut mag = Vec::new();
        if x != 0 {
            mag.push(x);
        }
        BigInt { neg: false, mag }
    }

    /// From an `i64`.
    pub fn from_i64(x: i64) -> BigInt {
        let mag = vec![x.unsigned_abs()];
        BigInt { neg: x < 0, mag: if x == 0 { Vec::new() } else { mag } }
    }

    /// True when the value is zero.
    pub fn is_zero(&self) -> bool {
        self.mag.is_empty()
    }

    /// True when the value is negative.
    pub fn is_neg(&self) -> bool {
        self.neg && !self.mag.is_empty()
    }

    /// Absolute value.
    pub fn abs(&self) -> BigInt {
        BigInt { neg: false, mag: self.mag.clone() }
    }

    /// Negation.
    pub fn negate(&self) -> BigInt {
        if self.mag.is_empty() {
            BigInt::zero()
        } else {
            BigInt { neg: !self.neg, mag: self.mag.clone() }
        }
    }

    /// Ordering of two values.
    pub fn cmp(&self, o: &BigInt) -> Ordering {
        match (self.is_neg(), o.is_neg()) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => cmp_mag(&self.mag, &o.mag),
            (true, true) => cmp_mag(&o.mag, &self.mag),
        }
    }

    /// `self + o`.
    pub fn add(&self, o: &BigInt) -> BigInt {
        if self.neg == o.neg {
            BigInt { neg: self.neg, mag: add_mag(&self.mag, &o.mag) }
        } else {
            match cmp_mag(&self.mag, &o.mag) {
                Ordering::Equal => BigInt::zero(),
                Ordering::Greater => BigInt { neg: self.neg, mag: sub_mag(&self.mag, &o.mag) },
                Ordering::Less => BigInt { neg: o.neg, mag: sub_mag(&o.mag, &self.mag) },
            }
        }
    }

    /// `self - o`.
    pub fn sub(&self, o: &BigInt) -> BigInt {
        self.add(&o.negate())
    }

    /// `self * o`.
    pub fn mul(&self, o: &BigInt) -> BigInt {
        let mag = mul_mag(&self.mag, &o.mag);
        if mag.is_empty() {
            BigInt::zero()
        } else {
            BigInt { neg: self.neg != o.neg, mag }
        }
    }

    /// Truncated division: `(self / o, self % o)`, the remainder has the dividend's sign.
    pub fn div_rem(&self, o: &BigInt) -> (BigInt, BigInt) {
        let (q, r) = div_rem_mag(&self.mag, &o.mag);
        let q = if q.is_empty() { BigInt::zero() } else { BigInt { neg: self.neg != o.neg, mag: q } };
        let r = if r.is_empty() { BigInt::zero() } else { BigInt { neg: self.neg, mag: r } };
        (q, r)
    }

    /// Exact division; panics when the remainder is not zero (LLL's updates are exact).
    pub fn div_exact(&self, o: &BigInt) -> BigInt {
        let (q, r) = self.div_rem(o);
        if !r.is_zero() { panic!("BigInt::div_exact: {} not divisible by {} (rem {})", self.to_text(), o.to_text(), r.to_text()); }
        q
    }

    /// `self` raised to a small power.
    pub fn pow_u32(&self, e: u32) -> BigInt {
        let mut out = BigInt::from_u64(1);
        for _ in 0..e {
            out = out.mul(self);
        }
        out
    }

    /// Greatest common divisor of two values (nonnegative).
    pub fn gcd(&self, o: &BigInt) -> BigInt {
        let mut a = self.abs();
        let mut b = o.abs();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }

    /// Decimal text (for debugging and tests).
    pub fn to_text(&self) -> String {
        if self.mag.is_empty() {
            return "0".to_string();
        }
        let ten = BigInt::from_u64(10);
        let mut v = self.abs();
        let mut digits = Vec::new();
        while !v.is_zero() {
            let (q, r) = v.div_rem(&ten);
            digits.push((r.mag.first().copied().unwrap_or(0) + b'0' as u64) as u8);
            v = q;
        }
        if self.neg {
            digits.push(b'-');
        }
        digits.reverse();
        String::from_utf8(digits).unwrap()
    }

    /// The number of bits of the magnitude (0 for zero).
    pub fn bits(&self) -> usize {
        match self.mag.last() {
            None => 0,
            Some(&top) => 64 * self.mag.len() - top.leading_zeros() as usize,
        }
    }

    /// The value as a `u64`, when it fits (non-negative and one limb).
    pub fn to_u64(&self) -> Option<u64> {
        if self.is_neg() {
            return None;
        }
        match self.mag.len() {
            0 => Some(0),
            1 => Some(self.mag[0]),
            _ => None,
        }
    }

    /// `self mod m` for a small modulus: the non-negative remainder in `0..m`.
    pub fn rem_u64(&self, m: u64) -> u64 {
        let mm = m as u128;
        let mut r: u128 = 0;
        for &limb in self.mag.iter().rev() {
            r = ((r << 64) | limb as u128) % mm;
        }
        r as u64
    }

    /// `self * 2^k`.
    pub fn shl(&self, k: usize) -> BigInt {
        if self.is_zero() {
            return BigInt::zero();
        }
        let limbs = k / 64;
        let bits = (k % 64) as u32;
        let mut mag = vec![0u64; limbs];
        let mut carry = 0u64;
        for &l in &self.mag {
            if bits == 0 {
                mag.push(l);
            } else {
                mag.push((l << bits) | carry);
                carry = l >> (64 - bits);
            }
        }
        if bits != 0 && carry != 0 {
            mag.push(carry);
        }
        norm(&mut mag);
        BigInt { neg: self.neg, mag }
    }

    /// Parse a decimal string (`-` or `+` sign allowed).
    pub fn from_decimal(s: &str) -> Option<BigInt> {
        let t = s.trim();
        if t.is_empty() {
            return None;
        }
        let (neg, digits) = match t.as_bytes()[0] {
            b'-' => (true, &t[1..]),
            b'+' => (false, &t[1..]),
            _ => (false, t),
        };
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let ten = BigInt::from_u64(10);
        let mut out = BigInt::zero();
        for ch in digits.bytes() {
            out = out.mul(&ten).add(&BigInt::from_u64((ch - b'0') as u64));
        }
        Some(if neg { out.negate() } else { out })
    }

    /// The value as an `i64`, when it fits.
    pub fn to_i64(&self) -> Option<i64> {
        if self.mag.len() > 1 {
            return None;
        }
        let v = self.mag.first().copied().unwrap_or(0);
        if self.is_neg() {
            if v > i64::MAX as u64 + 1 {
                return None;
            }
            Some((v as i64).wrapping_neg())
        } else if v > i64::MAX as u64 {
            None
        } else {
            Some(v as i64)
        }
    }
}

fn dot(a: &[BigInt], b: &[BigInt]) -> BigInt {
    let mut s = BigInt::zero();
    for (x, y) in a.iter().zip(b.iter()) {
        s = s.add(&x.mul(y));
    }
    s
}

// ------------------------------------------------------------------------------ LLL

/// Nearest integer to `a / b` (`b > 0`), ties away from zero.
fn round_div(a: &BigInt, b: &BigInt) -> BigInt {
    let (q, r) = a.div_rem(b);
    let two_r = r.abs().mul(&BigInt::from_u64(2));
    if two_r.cmp(b) != Ordering::Less {
        if a.is_neg() {
            q.sub(&BigInt::from_u64(1))
        } else {
            q.add(&BigInt::from_u64(1))
        }
    } else {
        q
    }
}

/// LLL-reduce an integer row basis (Cohen's integral formulation, delta = 3/4).
///
/// The Gram-Schmidt data is kept as the integers `d[i] = det Gram(b[0..i-1])` and
/// `lam[i][j] = d[j+1] * mu[i][j]`; a swap is the O(n) exchange update of `proof/03`.
pub fn lll(basis: &[Vec<BigInt>]) -> Vec<Vec<BigInt>> {
    let mut b: Vec<Vec<BigInt>> = basis.to_vec();
    let n = b.len();
    if n == 0 {
        return b;
    }
    let width = b[0].len();
    let one = BigInt::from_u64(1);
    let two = BigInt::from_u64(2);
    let three = BigInt::from_u64(3);
    let four = BigInt::from_u64(4);

    let mut d: Vec<BigInt> = vec![BigInt::zero(); n + 1];
    d[0] = one.clone();
    let mut lam: Vec<Vec<BigInt>> = vec![vec![BigInt::zero(); n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut u = dot(&b[i], &b[j]);
            for kk in 0..j {
                u = d[kk + 1].mul(&u).sub(&lam[i][kk].mul(&lam[j][kk])).div_exact(&d[kk]);
            }
            if j < i {
                lam[i][j] = u;
            } else {
                d[i + 1] = u;
            }
        }
        assert!(!d[i + 1].is_zero(), "lll: basis rows must be linearly independent");
    }

    let mut k = 1usize;
    while k < n {
        for j in (0..k).rev() {
            if lam[k][j].mul(&two).abs().cmp(&d[j + 1]) == Ordering::Greater {
                let q = round_div(&lam[k][j], &d[j + 1]);
                for t in 0..width {
                    b[k][t] = b[k][t].sub(&q.mul(&b[j][t]));
                }
                lam[k][j] = lam[k][j].sub(&q.mul(&d[j + 1]));
                for i in 0..j {
                    lam[k][i] = lam[k][i].sub(&q.mul(&lam[j][i]));
                }
            }
        }
        // Lovasz: 4*d[k+1]*d[k-1] >= 3*d[k]^2 - 4*lam[k][k-1]^2.
        let lhs = d[k + 1].mul(&d[k - 1]).mul(&four);
        let rhs = d[k].mul(&d[k]).mul(&three).sub(&lam[k][k - 1].mul(&lam[k][k - 1]).mul(&four));
        if lhs.cmp(&rhs) != Ordering::Less {
            k += 1;
            continue;
        }
        b.swap(k, k - 1);
        for j in 0..k - 1 {
            let t = lam[k][j].clone();
            lam[k][j] = lam[k - 1][j].clone();
            lam[k - 1][j] = t;
        }
        let lamv = lam[k][k - 1].clone();
        let bnew = d[k + 1].mul(&d[k - 1]).add(&lamv.mul(&lamv)).div_exact(&d[k]);
        for i in k + 1..n {
            let t = lam[i][k].clone();
            lam[i][k] = d[k + 1].mul(&lam[i][k - 1]).sub(&lamv.mul(&t)).div_exact(&d[k]);
            lam[i][k - 1] = bnew.mul(&t).add(&lamv.mul(&lam[i][k])).div_exact(&d[k + 1]);
        }
        d[k] = bnew;
        k = if k > 1 { k - 1 } else { 1 };
    }
    b
}

// ---------------------------------------------------------------------- rationals

/// A rational number, reduced, denominator positive.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Rat {
    num: BigInt,
    den: BigInt,
}

impl Rat {
    fn new(num: BigInt, den: BigInt) -> Rat {
        if num.is_zero() {
            return Rat { num: BigInt::zero(), den: BigInt::from_u64(1) };
        }
        let mut num = num;
        let mut den = den;
        if den.is_neg() {
            num = num.negate();
            den = den.negate();
        }
        let g = num.gcd(&den);
        if !g.is_zero() {
            num = num.div_exact(&g);
            den = den.div_exact(&g);
        }
        Rat { num, den }
    }

    fn is_zero(&self) -> bool {
        self.num.is_zero()
    }

    fn sub(&self, o: &Rat) -> Rat {
        Rat::new(self.num.mul(&o.den).sub(&o.num.mul(&self.den)), self.den.mul(&o.den))
    }

    fn mul(&self, o: &Rat) -> Rat {
        Rat::new(self.num.mul(&o.num), self.den.mul(&o.den))
    }

    fn div(&self, o: &Rat) -> Rat {
        Rat::new(self.num.mul(&o.den), self.den.mul(&o.num))
    }

    fn negate(&self) -> Rat {
        Rat { num: self.num.negate(), den: self.den.clone() }
    }
}

fn poly_trim(p: &mut Vec<Rat>) {
    while p.len() > 1 && p.last().map(|c| c.is_zero()).unwrap_or(false) {
        p.pop();
    }
}

fn poly_gcd(mut a: Vec<Rat>, mut b: Vec<Rat>) -> Vec<Rat> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !(b.len() == 1 && b[0].is_zero()) {
        while a.len() >= b.len() && !(a.len() == 1 && a[0].is_zero()) {
            let shift = a.len() - b.len();
            let factor = a.last().unwrap().div(b.last().unwrap());
            for i in 0..b.len() {
                a[shift + i] = a[shift + i].sub(&factor.mul(&b[i]));
            }
            poly_trim(&mut a);
        }
        std::mem::swap(&mut a, &mut b);
    }
    if let Some(lead) = a.last().cloned() {
        if !lead.is_zero() {
            for c in a.iter_mut() {
                *c = c.div(&lead);
            }
        }
    }
    a
}

// ------------------------------------------------------------------ Coppersmith

fn mod_inverse(a: u64, n: u64) -> Option<u64> {
    let n_i = n as i128;
    let (mut old_r, mut r) = (a as i128, n_i);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let ns = old_s - q * s;
        old_s = s;
        s = ns;
    }
    if old_r != 1 {
        return None;
    }
    Some((((old_s % n_i) + n_i) % n_i) as u64)
}

/// The smallest lattice size `m` whose Howgrave-Graham bound covers `x_bound`
/// (`theta(m) = (m-1)/(2(2m-1)) >= log(x_bound)/log(n) + 0.02`).
/// `c_LLL(3)` in node-equivalents, measured in Rust: 0.41 ms / 53 ns = 7.8e3.
const C_LLL3_NODES: f64 = 7.8e3;
/// Growth of `c_LLL(m)` with the lattice size, measured in Rust (least squares, m = 2..6).
const C_LLL_EXP: f64 = 4.75;

pub fn choose_m(n: u64, x_bound: u64) -> usize {
    let ratio = (x_bound as f64).ln() / (n as f64).ln();
    let digits = (n as f64).log10();
    let mut best: Option<(f64, usize)> = None;
    for m in 2..20usize {
        let theta = (m as f64 - 1.0) / (2.0 * (2.0 * m as f64 - 1.0));
        if theta < ratio + 0.02 {
            continue;
        }
        // Cost model refit to the Rust measurements (`-O`, `coppersmith_lsb`, m = 2..6,
        // three n): c_LLL(3) ~ 0.41 ms against c_node = 53 ns, i.e. ~7.8e3 node-equivalents
        // (the Python figure is 5e4), and the cost grows like m^4.75 (least squares over
        // 15 points; the per-n exponents run 4.2 to 5.5).
        let k = ((m as f64) / (4.0 * m as f64 - 2.0) * digits).ceil();
        let c_lll = C_LLL3_NODES * (m as f64 / 3.0).powf(C_LLL_EXP);
        let cost = (c_lll + 1.0) * 10f64.powf(k - 1.0);
        if best.map_or(true, |(c, _)| cost < c) {
            best = Some((cost, m));
        }
    }
    best.map(|(_, m)| m).unwrap_or(20)
}

/// Find a divisor `d` of `n` with `d == p0 (mod r)` and `0 <= (d - p0)/r < x_bound`.
///
/// The lattice of `proof/04`: rows `N^(m-i) f^i` and `x^i f^m` for `f(x) = x + c`,
/// `c = p0 * r^-1 mod n`; LLL-reduce; take the gcd of the two shortest rows and read the
/// root.  Returns `None` when `gcd(r, n) != 1` or no linear integer root appears.
pub fn coppersmith_lsb(n: u64, p0: u64, r: u64, x_bound: u64, m: usize) -> Option<u64> {
    if x_bound == 0 || m == 0 {
        return None;
    }
    let inv = mod_inverse(r % n, n)?;
    let c = (p0 as u128 * inv as u128 % n as u128) as u64;

    let dim = 2 * m;
    let n_big = BigInt::from_u64(n);
    let c_big = BigInt::from_u64(c);
    let x_big = BigInt::from_u64(x_bound);

    // powers
    let mut npow = vec![BigInt::from_u64(1); m + 1];
    let mut cpow = vec![BigInt::from_u64(1); m + 1];
    for i in 1..=m {
        npow[i] = npow[i - 1].mul(&n_big);
        cpow[i] = cpow[i - 1].mul(&c_big);
    }
    let mut xpow = vec![BigInt::from_u64(1); dim + 1];
    for i in 1..=dim {
        xpow[i] = xpow[i - 1].mul(&x_big);
    }
    // binomials C(i, k) for i <= m
    let mut binom = vec![vec![0u64; m + 1]; m + 1];
    for i in 0..=m {
        binom[i][0] = 1;
        for k in 1..=i {
            binom[i][k] = binom[i - 1][k - 1] + if k <= i - 1 { binom[i - 1][k] } else { 0 };
        }
    }

    let mut rows: Vec<Vec<BigInt>> = Vec::with_capacity(dim);
    for i in 0..m {
        let mut row = vec![BigInt::zero(); dim];
        for k in 0..=i {
            let coef = npow[m - i]
                .mul(&BigInt::from_u64(binom[i][k]))
                .mul(&cpow[i - k])
                .mul(&xpow[k]);
            row[k] = coef;
        }
        rows.push(row);
    }
    for i in 0..m {
        let mut row = vec![BigInt::zero(); dim];
        for k in 0..=m {
            let coef = BigInt::from_u64(binom[m][k]).mul(&cpow[m - k]).mul(&xpow[i + k]);
            row[i + k] = coef;
        }
        rows.push(row);
    }

    let red = lll(&rows);
    let mut polys: Vec<Vec<Rat>> = Vec::new();
    for row in red.iter().take(2) {
        let p: Vec<Rat> = (0..dim)
            .map(|k| Rat::new(row[k].clone(), xpow[k].clone()))
            .collect();
        polys.push(p);
    }
    let g = poly_gcd(polys[0].clone(), polys[1].clone());
    if g.len() != 2 || g[1].is_zero() {
        return None;
    }
    let root = g[0].negate().div(&g[1]);
    if root.den != BigInt::from_u64(1) {
        return None;
    }
    let x = root.num.to_i64()?;
    if x < 0 {
        return None;
    }
    let d = p0 as u128 + r as u128 * x as u128;
    if d == 0 || d >= n as u128 {
        return None;
    }
    let d = d as u64;
    if n % d == 0 {
        Some(d)
    } else {
        None
    }
}

/// Factor `n` with the cut ladder: walk rung `ceil(d/2)` (streamed: the units mod `10^k`)
/// and run one Coppersmith lattice per candidate; falls back to `ladder` for
/// `isqrt(n) <= 10_000`.
pub fn ladder_cut(n: u64) -> Option<Factor> {
    ladder_cut_with(n, |_, _, _| {})
}

/// `ladder_cut` with a progress callback: `on(k, tested, total)` after every candidate.
pub fn ladder_cut_with<F: FnMut(u32, u64, u64)>(n: u64, mut on: F) -> Option<Factor> {
    if n < 4 {
        return None;
    }
    if n % 2 == 0 {
        return Some(Factor { a: 2, b: n / 2, width: 1, tested: 1 });
    }
    if n % 5 == 0 && n % 3 != 0 {
        let q = n / 5;
        if q < 2 {
            return None;
        }
        return Some(Factor { a: 5, b: q, width: 1, tested: 1 });
    }
    let limit = crate::isqrt(n);
    let digits = limit.to_string().len() as u32;
    let k = (digits + 1) / 2;
    let r = 10u64.pow(k);
    let x_bound = limit / r + 1;
    let m = choose_m(n, x_bound);
    let invertible = {
        let mut a = r;
        let mut b = n;
        while b != 0 {
            let t = a % b;
            a = b;
            b = t;
        }
        a == 1
    };
    let total = 4 * 10u64.pow(k - 1);
    let mut tested: u64 = 0;
    for a in 1..r {
        if a % 2 == 0 || a % 5 == 0 {
            continue;
        }
        tested += 1;
        on(k, tested, total);
        if a > 1 && a <= limit && n % a == 0 {
            return Some(Factor { a, b: n / a, width: k, tested });
        }
        if invertible {
            if let Some(d) = coppersmith_lsb(n, a, r, x_bound, m) {
                let (lo, hi) = if d <= n / d { (d, n / d) } else { (n / d, d) };
                return Some(Factor { a: lo, b: hi, width: k, tested });
            }
        }
    }
    if limit <= 10_000 {
        return crate::ladder(n);
    }
    None
}

/// The floor of the square root of a non-negative `BigInt` (Newton's method).
pub fn isqrt_big(n: &BigInt) -> BigInt {
    if n.is_zero() || n.is_neg() {
        return BigInt::zero();
    }
    let two = BigInt::from_u64(2);
    let mut x = BigInt::from_u64(1).shl(n.bits() / 2 + 1);
    loop {
        let (q, _) = n.div_rem(&x);
        let y = x.add(&q).div_rem(&two).0;
        if y.cmp(&x) != Ordering::Less {
            return x;
        }
        x = y;
    }
}

/// A factor pair of a big `n` found by the digit ladder, and the work spent.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigFactor {
    /// The smaller factor.
    pub a: BigInt,
    /// The larger factor.
    pub b: BigInt,
    /// The rung the ladder found `a` on: the number of digits of `a`.
    pub width: u32,
    /// How many rung nodes the walk examined.
    pub tested: u64,
}

/// The smallest divisor `a` of a big `n` with `1 < a <= limit` and `gcd(a, 10) == 1`,
/// streaming the units modulo 30030 after trying 3, 7, 11 and 13.
fn smallest_unit_divisor_big<F: FnMut(u32, u64, u64)>(
    n: &BigInt,
    limit: u64,
    on: &mut F,
) -> Option<u64> {
    for &p in crate::WHEEL_PRIMES.iter() {
        if p <= limit && n.rem_u64(p) == 0 {
            return Some(p);
        }
    }
    let mut base: u64 = 0;
    while base <= limit {
        for &u in crate::WHEEL_UNITS.iter() {
            let a = match base.checked_add(u) {
                Some(a) => a,
                None => return None,
            };
            if a > limit {
                return None;
            }
            let (w, pos, size) = crate::walk_progress(a);
            on(w, pos, size);
            if a > 1 && n.rem_u64(a) == 0 {
                return Some(a);
            }
        }
        base = match base.checked_add(crate::WHEEL) {
            Some(b) => b,
            None => return None,
        };
    }
    None
}

/// Factor a big `n` with the digit ladder: the same streaming walk as `crate::ladder`
/// (units modulo 30030, after 3, 7, 11 and 13), on `BigInt`.
///
/// Returns the smallest factor pair with `width` and `tested` as [`crate::walk_cost`]
/// computes them, or `None` when `n` is prime — or when the smaller factor is above
/// `u64::MAX`, which the search cannot reach in any case (it would need `isqrt(n)`
/// divisions).
pub fn ladder_big(n: &BigInt) -> Option<BigFactor> {
    ladder_big_with(n, |_, _, _| {})
}

/// `ladder_big` with a progress callback: `on(width, tested_in_rung, rung_size)` is called
/// for every wheel unit tried, with the position the rung walk would report at that `a`.
pub fn ladder_big_with<F: FnMut(u32, u64, u64)>(n: &BigInt, mut on: F) -> Option<BigFactor> {
    if n.is_neg() {
        return None;
    }
    let four = BigInt::from_u64(4);
    if n.cmp(&four) == Ordering::Less {
        return None;
    }
    if n.rem_u64(2) == 0 {
        let (b, _) = n.div_rem(&BigInt::from_u64(2));
        return Some(BigFactor { a: BigInt::from_u64(2), b, width: 1, tested: 1 });
    }
    if n.rem_u64(5) == 0 && n.rem_u64(3) != 0 {
        let (b, _) = n.div_rem(&BigInt::from_u64(5));
        if b.cmp(&BigInt::from_u64(2)) == Ordering::Less {
            return None; // n = 5 is prime
        }
        return Some(BigFactor { a: BigInt::from_u64(5), b, width: 1, tested: 1 });
    }
    let limit = isqrt_big(n);
    let cap = limit.to_u64()?; // a factor above u64::MAX is out of the search's reach
    let a = smallest_unit_divisor_big(n, cap, &mut on)?;
    let (b, _) = n.div_rem(&BigInt::from_u64(a));
    let (width, tested) = crate::walk_cost(a);
    Some(BigFactor { a: BigInt::from_u64(a), b, width, tested })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The bitwise shift-subtract division, kept as the reference for Algorithm D.
    fn div_rem_bitwise(a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
        if cmp_mag(a, b) == Ordering::Less {
            return (Vec::new(), a.to_vec());
        }
        let bits = a.len() * 64;
        let mut q = vec![0u64; a.len()];
        let mut r: Vec<u64> = Vec::new();
        for i in (0..bits).rev() {
            let mut carry = 0u64;
            for limb in r.iter_mut() {
                let nc = *limb >> 63;
                *limb = (*limb << 1) | carry;
                carry = nc;
            }
            if carry != 0 {
                r.push(carry);
            }
            if (a[i / 64] >> (i % 64)) & 1 == 1 {
                if r.is_empty() {
                    r.push(1);
                } else {
                    r[0] |= 1;
                }
            }
            if cmp_mag(&r, b) != Ordering::Less {
                r = sub_mag(&r, b);
                q[i / 64] |= 1 << (i % 64);
            }
        }
        norm(&mut q);
        (q, r)
    }

    #[test]
    fn division_matches_the_bitwise_reference() {
        let mut seed = 0x1234_5678_9abc_def0u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for _ in 0..200 {
            let la = 1 + (next() % 5) as usize;
            let lb = 1 + (next() % la as u64) as usize;
            let a: Vec<u64> = (0..la).map(|_| next()).collect();
            let b: Vec<u64> = (0..lb).map(|_| next()).collect();
            let (mut q1, mut r1) = div_rem_mag(&a, &b);
            let (mut q2, mut r2) = div_rem_bitwise(&a, &b);
            norm(&mut q1);
            norm(&mut r1);
            norm(&mut q2);
            norm(&mut r2);
            assert_eq!((q1, r1), (q2, r2));
        }
    }

    #[test]
    fn bigint_decimal_and_bits() {
        let n = BigInt::from_decimal("1385714527346956804281479401").unwrap();
        assert_eq!(n.to_text(), "1385714527346956804281479401");
        assert_eq!(n.bits(), 91);
        assert_eq!(n.rem_u64(2), 1);
        assert_eq!(n.rem_u64(10), 1);
        assert_eq!(BigInt::from_decimal("-42").unwrap().to_text(), "-42");
        assert_eq!(BigInt::from_decimal("12x"), None);
        assert_eq!(BigInt::from_decimal(""), None);
        assert_eq!(BigInt::from_u64(1).shl(64).to_text(), "18446744073709551616");
    }

    #[test]
    fn big_isqrt() {
        let ten20 = BigInt::from_decimal("100000000000000000000").unwrap();
        assert_eq!(isqrt_big(&ten20).to_text(), "10000000000");
        let one = BigInt::from_u64(1);
        assert_eq!(isqrt_big(&ten20.sub(&one)).to_text(), "9999999999");
        assert_eq!(isqrt_big(&ten20.add(&one)).to_text(), "10000000000");
        assert_eq!(isqrt_big(&BigInt::zero()).to_text(), "0");
        assert_eq!(isqrt_big(&BigInt::from_u64(15)).to_text(), "3");
        assert_eq!(isqrt_big(&BigInt::from_u64(16)).to_text(), "4");
    }

    #[test]
    fn ladder_big_matches_ladder() {
        for n in 4u64..400 {
            let small = crate::ladder(n);
            let big = ladder_big(&BigInt::from_u64(n));
            let got = big.map(|f| (f.a.to_u64().unwrap(), f.b.to_u64().unwrap(), f.width, f.tested));
            assert_eq!(got, small.map(|f| (f.a, f.b, f.width, f.tested)), "n = {n}");
        }
    }

    #[test]
    fn ladder_big_factors_above_u64() {
        // 1009 * (10^20 + 3): 23 digits, beyond u64
        let q = BigInt::from_decimal("100000000000000000039").unwrap(); // prime
        let n = q.mul(&BigInt::from_u64(1009));
        assert!(n.to_u64().is_none());
        let f = ladder_big(&n).unwrap();
        assert_eq!(f.a.to_u64(), Some(1009));
        assert_eq!(f.b, q);
        assert_eq!((f.width, f.tested), crate::walk_cost(1009));
        // even and multiples of 5 behave as in the u64 ladder
        let f = ladder_big(&n.mul(&BigInt::from_u64(2))).unwrap();
        assert_eq!(f.a.to_u64(), Some(2));
        assert_eq!(f.a.mul(&f.b), n.mul(&BigInt::from_u64(2)));
        assert!(ladder_big(&BigInt::from_u64(3)).is_none());
        // a factor above u64::MAX is out of reach: isqrt(n) does not fit in u64
        let huge = BigInt::from_decimal("10000000000000000000000000000000000000001").unwrap();
        assert!(ladder_big(&huge).is_none());
    }

    #[test]
    fn bigint_arithmetic() {
        let a = BigInt::from_u64(u64::MAX);
        let b = BigInt::from_u64(1);
        assert_eq!(a.add(&b).to_text(), "18446744073709551616");
        assert_eq!(a.mul(&a).to_text(), "340282366920938463426481119284349108225");
        let (q, r) = a.mul(&a).div_rem(&a);
        assert_eq!(q.to_text(), a.to_text());
        assert!(r.is_zero());
        let (q, r) = BigInt::from_u64(100).div_rem(&BigInt::from_u64(7));
        assert_eq!((q.to_text(), r.to_text()), ("14".to_string(), "2".to_string()));
        assert_eq!(BigInt::from_i64(-6).gcd(&BigInt::from_i64(9)).to_text(), "3");
        assert_eq!(BigInt::from_u64(10).pow_u32(20).to_text(), "100000000000000000000");
        assert_eq!(BigInt::from_i64(-5).sub(&BigInt::from_i64(3)).to_text(), "-8");
        assert_eq!(BigInt::from_i64(-5).mul(&BigInt::from_i64(-3)).to_text(), "15");
    }

    #[test]
    fn lll_reduces_a_small_basis() {
        // The same bases the Python lll is tested on.
        let rows = vec![
            vec![BigInt::from_i64(7), BigInt::from_i64(1)],
            vec![BigInt::from_i64(3), BigInt::from_i64(4)],
        ];
        let red = lll(&rows);
        assert_eq!(red[0], vec![BigInt::from_i64(3), BigInt::from_i64(4)]);
        assert_eq!(red[1], vec![BigInt::from_i64(4), BigInt::from_i64(-3)]);
        // an already reduced basis is left alone
        let rows = vec![
            vec![BigInt::from_i64(4), BigInt::from_i64(1), BigInt::from_i64(0)],
            vec![BigInt::from_i64(0), BigInt::from_i64(4), BigInt::from_i64(1)],
            vec![BigInt::from_i64(0), BigInt::from_i64(0), BigInt::from_i64(4)],
        ];
        assert_eq!(lll(&rows), rows);
    }

    #[test]
    fn choose_m_uses_the_rust_cost_model() {
        // c_LLL(3)/c_node = 7.8e3 and c_LLL ~ m^4.75, measured on this machine
        assert_eq!(choose_m(1009 * 1013, 11), 3);
        assert_eq!(choose_m(1_000_000_007, 7), 3);
        assert_eq!(choose_m(1_000_000_000_007, 100), 3);
        assert_eq!(choose_m(1_000_000_000_000_000_007, 10_000), 17);
    }

    #[test]
    fn coppersmith_finds_the_root() {
        assert_eq!(coppersmith_lsb(1009 * 1013, 9, 100, 11, 3), Some(1009));
        assert_eq!(coppersmith_lsb(1009 * 1013, 9, 100, 11, 5), Some(1009));
        assert_eq!(coppersmith_lsb(10007 * 10009, 7, 1000, 11, 3), Some(10007));
        assert_eq!(coppersmith_lsb(1009 * 1013, 1, 100, 11, 3), None);
    }

    #[test]
    fn ladder_cut_matches_python() {
        let f = ladder_cut(1009 * 1013).unwrap();
        assert_eq!((f.a, f.b, f.width, f.tested), (1009, 1013, 2, 4));
        let g = ladder_cut(143).unwrap();
        assert_eq!((g.a, g.b, g.width, g.tested), (11, 13, 1, 1));
        let h = ladder_cut(121).unwrap();
        assert_eq!((h.a, h.b), (11, 11));
        assert!(ladder_cut(101).is_none());
        assert_eq!(choose_m(1009 * 1013, 11), 3);
    }

    #[test]
    fn ladder_cut_agrees_with_ladder() {
        for n in 4u64..300 {
            let a = ladder_cut(n).map(|f| (f.a, f.b));
            let b = crate::ladder(n).map(|f| (f.a, f.b));
            assert_eq!(a, b, "n = {n}");
        }
    }
}
