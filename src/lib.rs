//! The least-significant-digit ladder: a factor search that guesses the low digits of
//! `a` and `b` from the unit digit up, one digit per rung.
//!
//! The `lattice` module adds LLL and the least-significant-bit Coppersmith step (a port of
//! `python/nary/coppersmith.py`), with a small `BigInt` so the crate stays dependency-free.
//!
//! On rung `width` a node holds the low `width` digits of each factor, a residue pair
//! `a * b == n (mod 10^width)`. Growing a node picks the next digit of `a`; the next digit
//! of `b` is then forced, because `a` is a unit modulo `10^width`. Every child of every
//! node survives the congruence, so the ladder eliminates nothing: rung `width` always
//! holds `4 * 10^(width - 1)` nodes, the number of units modulo `10^width`.

pub mod ffi;
pub mod lattice;

/// The digits a factor coprime to 10 can end in.
const UNIT_DIGITS: [u64; 4] = [1, 3, 7, 9];

/// A live candidate on the digit ladder: the low `width` digits of each factor.
///
/// `a` and `b` are residues modulo `10^width` and satisfy `a * b == n (mod 10^width)`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Rung {
    /// How many low digits `a` and `b` hold.
    pub width: u32,
    /// The low `width` digits of the first factor.
    pub a: u64,
    /// The low `width` digits of the second factor, forced by `a`.
    pub b: u64,
}

/// A factor pair found by the ladder, and the work spent finding it.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Factor {
    /// The smaller factor.
    pub a: u64,
    /// The larger factor.
    pub b: u64,
    /// The rung the ladder found `a` on: the number of digits of `a`.
    pub width: u32,
    /// How many rung nodes the walk examined, including nodes it rejected.
    pub tested: u64,
}

/// 10^k.
fn pow10(k: u32) -> u64 {
    let mut p: u64 = 1;
    for _ in 0..k {
        p *= 10;
    }
    p
}

/// The inverse of a unit digit modulo 10.
fn inv10(d: u64) -> u64 {
    match d {
        1 => 1,
        3 => 7,
        7 => 3,
        _ => 9,
    }
}

/// The floor of the square root of `n`.
pub(crate) fn isqrt(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let bits = 64 - n.leading_zeros();
    let mut x: u64 = 1 << ((bits + 1) / 2);
    loop {
        let y = (x + n / x) / 2;
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// How many nodes rung `width` holds: `4 * 10^(width - 1)`, the count of units modulo
/// `10^width`. The ladder never drops a node on the congruence, so this is the whole rung.
pub fn rung_size(width: u32) -> u64 {
    if width == 0 {
        return 0;
    }
    4 * pow10(width - 1)
}

/// True while the node is still consistent with `n`: `a * b == n (mod 10^width)`.
///
/// Every node the ladder grows satisfies this, so this test eliminates nothing.
pub fn consistent(n: u64, node: Rung) -> bool {
    let m = pow10(node.width) as u128;
    (node.a as u128 * node.b as u128) % m == n as u128 % m
}

/// The data every child of a node shares: `(10^width, t, a^-1 mod 10, b mod 10)`.
///
/// `t = (n - a*b) / 10^width (mod 10)` costs one product of two `width`-digit numbers
/// and does not depend on the child digit, so it is computed once per node.
struct Prep {
    p: u128,
    t: u128,
    inv: u64,
    b0: u64,
}

fn prep(n: u64, node: Rung) -> Prep {
    let p = pow10(node.width) as u128;
    let m = p * 10;
    let t = ((n as u128 % m + m - (node.a as u128 * node.b as u128) % m) % m) / p;
    Prep { p, t, inv: inv10(node.a % 10), b0: node.b % 10 }
}

fn child_from(node: Rung, pr: &Prep, x: u64) -> Rung {
    let y = (((pr.t + 10 - (x as u128 * pr.b0 as u128) % 10) % 10) * pr.inv as u128) % 10;
    Rung {
        width: node.width + 1,
        a: node.a + x * pr.p as u64,
        b: node.b + y as u64 * pr.p as u64,
    }
}

/// The child of `node` whose next digit of `a` is `x`.
///
/// `a` grows to `a + x * 10^width`, and the next digit `y` of `b` is the unique digit with
/// `a * b == n (mod 10^(width + 1))`: `y = (t - x * b) * a^-1 (mod 10)`, where
/// `t = (n - a * b) / 10^width (mod 10)`.
pub fn child(n: u64, node: Rung, x: u64) -> Rung {
    child_from(node, &prep(n, node), x)
}

/// The ten children of `node` on the next rung, ascending in `a`.
pub fn grow(n: u64, node: Rung) -> Vec<Rung> {
    let pr = prep(n, node);
    (0..10).map(|x| child_from(node, &pr, x)).collect()
}

/// The wheel modulus `2*3*5*7*11*13` and its odd primes: the candidates coprime to 10 are
/// the units modulo `WHEEL` once 3, 7, 11 and 13 have been tried on their own.
pub(crate) const WHEEL: u64 = 30030;
pub(crate) const WHEEL_PRIMES: [u64; 4] = [3, 7, 11, 13];

const fn wheel_units() -> [u64; 5760] {
    let mut out = [0u64; 5760];
    let mut i = 0;
    let mut r = 1u64;
    while r < WHEEL {
        if r % 2 != 0 && r % 3 != 0 && r % 5 != 0 && r % 7 != 0 && r % 11 != 0 && r % 13 != 0 {
            out[i] = r;
            i += 1;
        }
        r += 1;
    }
    out
}

/// The 5760 residues in `[1, WHEEL)` coprime to `WHEEL`.
pub(crate) static WHEEL_UNITS: [u64; 5760] = wheel_units();

/// The number of decimal digits of `a` (`a >= 1`).
fn digits(a: u64) -> u32 {
    let mut d = 1;
    let mut v = a;
    while v >= 10 {
        v /= 10;
        d += 1;
    }
    d
}

/// The `(width, tested)` the rung walk reports when it first divides `n` at `a`.
///
/// Rung `w` is exactly the units below `10^w` in ascending order (proof/01, Corollary
/// 1.12), and the walk revisits every earlier node on each rung. So the nodes examined are
/// the full rungs `1..width-1` — `4 * (10^(width-1) - 1) / 9` of them — plus the position
/// of `a` inside rung `width`: `4 * (a / 10)` units in earlier decades, then its place in
/// `(1, 3, 7, 9)`. No rung has to be built to know it.
pub fn walk_cost(a: u64) -> (u32, u64) {
    let width = digits(a);
    let pos = match a % 10 {
        1 => 1u64,
        3 => 2,
        7 => 3,
        _ => 4,
    };
    let full = 4 * (pow10(width - 1) - 1) / 9;
    (width, full + 4 * (a / 10) + pos)
}

/// `(width, position inside the rung, rung size)` for the walk node at `a` — what the
/// progress callback reports: `walk_cost` counts from rung 1, this counts from the start
/// of `a`'s own rung.
pub fn walk_progress(a: u64) -> (u32, u64, u64) {
    let (w, tested) = walk_cost(a);
    let full = 4 * (pow10(w - 1) - 1) / 9;
    (w, tested - full, 4 * pow10(w - 1))
}

/// The smallest divisor `a` of `n` with `1 < a <= limit` and `gcd(a, 10) == 1`, found by
/// streaming the units modulo `WHEEL` (O(1) memory).
///
/// `on(width, tested_in_rung, rung_size)` is called for each unit tried, with the
/// `(width, tested)` the rung walk would report at that `a`.
fn smallest_unit_divisor<F: FnMut(u32, u64, u64)>(
    n: u64,
    limit: u64,
    on: &mut F,
) -> Option<u64> {
    for &p in WHEEL_PRIMES.iter() {
        if p <= limit && n % p == 0 {
            return Some(p);
        }
    }
    let mut base: u64 = 0;
    while base <= limit {
        for &u in WHEEL_UNITS.iter() {
            let a = base + u;
            if a > limit {
                return None;
            }
            let (w, pos, size) = walk_progress(a);
            on(w, pos, size);
            if a > 1 && n % a == 0 {
                return Some(a);
            }
        }
        base += WHEEL;
    }
    None
}

/// Factor `n` by streaming the ladder: the smallest factor pair, or `None` when `n` is
/// prime.
///
/// Rung `w` is the units below `10^w` in ascending order, so the walk is trial division in
/// disguise (proof/01, Corollary 1.12). This streams the candidates through the 30030
/// wheel — O(1) memory — and computes `width` and `tested` in closed form with
/// [`walk_cost`], so the answer is exactly the one [`ladder_walk`] gives.
pub fn ladder(n: u64) -> Option<Factor> {
    ladder_with(n, |_, _, _| {})
}

/// `ladder` with a progress callback: `on(width, tested_in_rung, rung_size)` is called for
/// every candidate tried (the FFI uses this for the Python progress bar).
pub fn ladder_with<F: FnMut(u32, u64, u64)>(n: u64, mut on: F) -> Option<Factor> {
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
    let a = smallest_unit_divisor(n, isqrt(n), &mut on)?;
    let (width, tested) = walk_cost(a);
    Some(Factor { a, b: n / a, width, tested })
}

/// The digit ladder walked for real: grow the rungs digit by digit and test every node.
///
/// Needs `O(4 * 10^(d - 1))` memory for a factor of `d` digits, because it keeps a whole
/// rung of `Rung` values alive. Kept for teaching and for cross-checking [`ladder`], which
/// returns the same `Factor` in O(1) memory.
pub fn ladder_walk(n: u64) -> Option<Factor> {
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
    let limit = isqrt(n);
    let n1 = n % 10;
    let mut rung: Vec<Rung> = UNIT_DIGITS
        .iter()
        .map(|&d| Rung { width: 1, a: d, b: (n1 * inv10(d)) % 10 })
        .collect();
    let mut width: u32 = 1;
    let mut tested: u64 = 0;
    loop {
        for node in &rung {
            tested += 1;
            if node.a > 1 && node.a <= limit && n % node.a == 0 {
                return Some(Factor { a: node.a, b: n / node.a, width, tested });
            }
        }
        if pow10(width) > limit {
            return None;
        }
        let prepared: Vec<(Rung, Prep)> = rung.iter().map(|&node| (node, prep(n, node))).collect();
        let mut next: Vec<Rung> = Vec::with_capacity(rung.len() * 10);
        for x in 0..10 {
            for (node, pr) in &prepared {
                next.push(child_from(*node, pr, x));
            }
        }
        rung = next;
        width += 1;
    }
}

/// Greatest common divisor of two integers.
fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// The floor of the square root of a 128-bit integer.
fn isqrt_u128(x: u128) -> u128 {
    if x < 2 {
        return x;
    }
    let mut r: u128 = 1 << ((128 - x.leading_zeros() + 1) / 2);
    loop {
        let y = (r + x / r) / 2;
        if y >= r {
            return r;
        }
        r = y;
    }
}

/// Factor `n` by streaming the rungs instead of storing them.
///
/// Rung `k` is exactly the ascending list of units modulo `10^k` (proof/01, Lemma 1.4),
/// so the walk can be enumerated in place: for each `k`, try every `a < 10^k` with
/// `gcd(a, 10) = 1`.  Same answer and the same `tested` count as `ladder`, with O(1)
/// memory instead of `4 * 10^(k-1)` nodes.
pub fn ladder_stream(n: u64) -> Option<Factor> {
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
    let limit = isqrt(n);
    let mut tested: u64 = 0;
    let mut width: u32 = 1;
    let mut p10: u64 = 10;
    loop {
        let mut a: u64 = 1;
        while a < p10 {
            if a % 2 != 0 && a % 5 != 0 {
                tested += 1;
                if a > 1 && a <= limit && n % a == 0 {
                    return Some(Factor { a, b: n / a, width, tested });
                }
            }
            a += 1;
        }
        if p10 > limit {
            return None;
        }
        p10 *= 10;
        width += 1;
    }
}

/// The residues in `1..wheel` that are coprime to `wheel`.
fn wheel_residues(wheel: u64) -> Vec<u64> {
    (1..wheel).filter(|&r| gcd(r, wheel) == 1).collect()
}

/// Same walk as `ladder_stream`, but only numbers coprime to `wheel` are tested.
///
/// `wheel` must be a multiple of 30 (30, 210, 30030, ...); anything else falls back to
/// `ladder_stream`.  Candidate density is `phi(wheel)/wheel`: 0.267 for 30, 0.229 for
/// 210, 0.192 for 30030, so a bigger wheel tests fewer numbers for the same answer.
pub fn ladder_wheel(n: u64, wheel: u64) -> Option<Factor> {
    // The wheel's own primes are trial-divided first, so a wheel without 3 would return
    // 5 as the smallest factor of 15.  Only wheels that are multiples of 30 are used.
    if wheel < 30 || wheel % 30 != 0 {
        return ladder_stream(n);
    }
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
    // A wheel skips every multiple of its primes, so those primes are tested first.
    let mut w = wheel;
    while w % 2 == 0 {
        w /= 2;
    }
    let mut p = 3u64;
    while p * p <= w {
        if w % p == 0 {
            if n % p == 0 {
                if p == n {
                    return None;
                }
                return Some(Factor { a: p, b: n / p, width: 1, tested: 1 });
            }
            while w % p == 0 {
                w /= p;
            }
        }
        p += 2;
    }
    if w > 1 && n % w == 0 {
        if w == n {
            return None;
        }
        return Some(Factor { a: w, b: n / w, width: 1, tested: 1 });
    }
    let limit = isqrt(n);
    let residues = wheel_residues(wheel);
    let mut tested: u64 = 0;
    let mut width: u32 = 1;
    let mut p10: u64 = 10;
    loop {
        let mut block: u64 = 0;
        while block < p10 {
            for &r in &residues {
                let a = block + r;
                if a >= p10 {
                    continue;
                }
                tested += 1;
                if a > 1 && a <= limit && n % a == 0 {
                    return Some(Factor { a, b: n / a, width, tested });
                }
            }
            block += wheel;
        }
        if p10 > limit {
            return None;
        }
        p10 *= 10;
        width += 1;
    }
}

/// The smallest prime factor of `n` by a segmented sieve of Eratosthenes over
/// `[5, isqrt(n)]`: the candidates are the **primes**, not the units modulo `10^k`.
///
/// The ladder's answer is always prime, so composite candidates are dead weight.  Density:
/// the units mod `10^k` are 0.4, the 30030 wheel is 0.19, the primes below `X` are
/// `1/ln X` — 2.4× fewer candidates than the wheel at `10^6`, 5.1× at `10^12`.  The sieve
/// is segmented (`BLOCK` numbers at a time), so memory is O(BLOCK), and `tested` counts
/// the primes tried (not the ladder's `walk_cost`).
pub fn ladder_sieve(n: u64) -> Option<Factor> {
    if n < 4 {
        return None;
    }
    if n % 2 == 0 {
        return Some(Factor { a: 2, b: n / 2, width: 1, tested: 1 });
    }
    if n % 3 == 0 {
        return Some(Factor { a: 3, b: n / 3, width: 1, tested: 1 });
    }
    if n % 5 == 0 {
        let q = n / 5;
        if q < 2 {
            return None;
        }
        return Some(Factor { a: 5, b: q, width: 1, tested: 1 });
    }
    let limit = isqrt(n);
    // base primes up to sqrt(limit) (<= 65536 for a u64)
    let root = isqrt(limit);
    let mut base: Vec<u64> = Vec::new();
    if root >= 2 {
        let mut sieve = vec![true; (root + 1) as usize];
        sieve[0] = false;
        sieve[1] = false;
        let mut i = 2u64;
        while i * i <= root {
            if sieve[i as usize] {
                let mut j = i * i;
                while j <= root {
                    sieve[j as usize] = false;
                    j += i;
                }
            }
            i += 1;
        }
        for (i, &is_p) in sieve.iter().enumerate() {
            if is_p {
                base.push(i as u64);
            }
        }
    }
    const BLOCK: u64 = 1 << 16;
    let mut tested: u64 = 0;
    let mut lo: u64 = 5;
    while lo <= limit {
        let hi = (lo + BLOCK - 1).min(limit);
        let mut mark = vec![true; (hi - lo + 1) as usize];
        for &p in base.iter() {
            if p * p > hi {
                break;
            }
            let mut m = ((lo + p - 1) / p) * p;
            if m < p * p {
                m = p * p;
            }
            while m <= hi {
                mark[(m - lo) as usize] = false;
                m += p;
            }
        }
        for (idx, &is_p) in mark.iter().enumerate() {
            if !is_p {
                continue;
            }
            let p = lo + idx as u64;
            tested += 1;
            if n % p == 0 {
                let (width, _) = walk_cost(p);
                return Some(Factor { a: p, b: n / p, width, tested });
            }
        }
        lo = hi + 1;
    }
    None
}

/// Primes used to sieve Lehman's `(k, a)` pairs.
const SIEVE_PRIMES: [u64; 20] = [
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73,
];

/// `x` cubed, in 128 bits so that `x` up to 2^22 cannot overflow.
fn cube(x: u64) -> u128 {
    let x = x as u128;
    x * x * x
}

/// The floor of the cube root of `n`, by binary search on `[0, 2^22]` (2^22 > cbrt(2^64)).
fn icbrt(n: u64) -> u64 {
    let mut lo: u64 = 0;
    let mut hi: u64 = 1 << 22;
    while lo < hi {
        let mid = (lo + hi + 1) / 2;
        if cube(mid) <= n as u128 {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    lo
}

/// Deterministic factoring in `O(n^(1/3) log n)`: Lehman's algorithm with a small-prime sieve.
///
/// Trial-divide to `floor(cbrt(n))`, then for `k = 1..=ceil(cbrt(n))` and `a` in
/// `[2*sqrt(kn), 2*sqrt(kn) + n^(1/6)/(4*sqrt(k))]` (proof/06, Theorem 6.1), a factor of
/// `n` appears when `a^2 - 4kn` is a square `b^2`, and then `gcd(a + b, n)` is a nontrivial
/// factor.  A prime `p` filters each `a`: `a^2 - 4kn` must be a quadratic residue mod `p`.
/// `k` is never skipped — `a^2 - b^2 = (a-b)(a+b)` hits every residue mod an odd prime.
///
/// `width` in the result is 0 (not a ladder rung); `tested` counts the trial-division
/// steps plus the `(k, a)` candidates that survived the sieve.
/// Probe budget: the Lehman probe runs at most this many multipliers `k` ...
const PROBE_K: u64 = 4096;
/// ... and at most about this many candidates `a` (each window is `n^(1/6)/(4*sqrt(k))`).
const PROBE_X: u64 = 200_000;

/// How many multipliers `k` the Lehman probe tries before the trial division: the largest
/// `k <= min(ceil(cbrt(n)), PROBE_K)` whose cumulative window stays within `PROBE_X`
/// (at least 1).
pub fn probe_kmax(n: u64) -> u64 {
    let k_lim = icbrt_ceil(n).min(PROBE_K);
    let n6 = (n as f64).powf(1.0 / 6.0);
    let mut used: u64 = 0;
    let mut k: u64 = 0;
    while k < k_lim {
        used += (n6 / (4.0 * ((k + 1) as f64).sqrt())) as u64 + 3;
        if used > PROBE_X && k >= 1 {
            break;
        }
        k += 1;
    }
    k
}

/// `ceil(cbrt(n))`.
fn icbrt_ceil(n: u64) -> u64 {
    let c = icbrt(n);
    if cube(c) == n as u128 {
        c
    } else {
        c + 1
    }
}

/// The quadratic-residue tables of `SIEVE_PRIMES`, built once.
fn qr_tables() -> Vec<(u64, Vec<bool>)> {
    SIEVE_PRIMES
        .iter()
        .map(|&pr| {
            let mut t = vec![false; pr as usize];
            for r in 0..pr {
                t[(r * r % pr) as usize] = true;
            }
            (pr, t)
        })
        .collect()
}

/// Lehman's search for one multiplier `k`: a divisor of `n`, or `None`.
///
/// Sound for any `n` (a hit is checked with `gcd`); complete over `k = 1..=ceil(cbrt(n))`
/// only when `n` has no prime factor `<= cbrt(n)`, which the trial division guarantees.
fn lehman_k(
    n: u64,
    k: u64,
    n6: f64,
    tables: &[(u64, Vec<bool>)],
    tested: &mut u64,
) -> Option<u64> {
    let kn4: u128 = 4 * k as u128 * n as u128;
    let s = isqrt_u128(kn4);
    let a_start = if s * s == kn4 { s } else { s + 1 };
    let span = (n6 / (4.0 * (k as f64).sqrt())) as u128 + 1;
    let a_end = a_start + span;
    for a in a_start..=a_end {
        let d = a * a - kn4;
        if !tables.iter().all(|(pr, t)| t[(d % *pr as u128) as usize]) {
            continue;
        }
        *tested += 1;
        let b = isqrt_u128(d);
        if b * b == d {
            let g = gcd((a + b) as u64, n);
            if g > 1 && g < n {
                return Some(g);
            }
        }
    }
    None
}

/// Deterministic factoring in `O(n^(1/3))`: Lehman's algorithm, three stages.
///
/// 1. **probe** — `k = 1..probe_kmax(n)` (a few thousand multipliers, ~200k candidates):
///    cheap and sound for any `n`, and it finds close factor pairs (`p ≈ q`) at once,
///    before the trial division can spend `cbrt(n)` steps.
/// 2. **trial division** to `floor(cbrt(n))`.
/// 3. **Lehman** for the remaining `k`, complete once the trial division has left `n` with
///    no factor `<= cbrt(n)`.
///
/// `width` in the result is 0 (not a ladder rung); `tested` counts the trial-division
/// steps plus the candidates that survived the quadratic-residue sieve.
pub fn lehman(n: u64) -> Option<Factor> {
    if n < 4 {
        return None;
    }
    if n % 2 == 0 {
        return Some(Factor { a: 2, b: n / 2, width: 0, tested: 1 });
    }
    let cbrt = icbrt(n);
    let ceil_cbrt = icbrt_ceil(n);
    let n6 = (n as f64).powf(1.0 / 6.0);
    let tables = qr_tables();
    let mut tested: u64 = 0;

    // 1. probe: small k first
    let pre = probe_kmax(n);
    for k in 1..=pre {
        if let Some(g) = lehman_k(n, k, n6, &tables, &mut tested) {
            let (lo, hi) = if g <= n / g { (g, n / g) } else { (n / g, g) };
            return Some(Factor { a: lo, b: hi, width: 0, tested });
        }
    }

    // 2. trial division to cbrt(n)
    let mut p: u64 = 3;
    while p <= cbrt {
        tested += 1;
        if n % p == 0 {
            return Some(Factor { a: p, b: n / p, width: 0, tested });
        }
        p += 2;
    }

    // 3. the rest of the Lehman window
    for k in pre + 1..=ceil_cbrt {
        if let Some(g) = lehman_k(n, k, n6, &tables, &mut tested) {
            let (lo, hi) = if g <= n / g { (g, n / g) } else { (n / g, g) };
            return Some(Factor { a: lo, b: hi, width: 0, tested });
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rung1(n: u64) -> Vec<Rung> {
        let n1 = n % 10;
        UNIT_DIGITS
            .iter()
            .map(|&d| Rung { width: 1, a: d, b: (n1 * inv10(d)) % 10 })
            .collect()
    }

    #[test]
    fn finds_the_smallest_factor_pair() {
        let a = ladder(91).unwrap();
        assert_eq!((a.a, a.b, a.width, a.tested), (7, 13, 1, 3));

        let b = ladder(143).unwrap();
        assert_eq!((b.a, b.b, b.width, b.tested), (11, 13, 2, 9));

        let c = ladder(899).unwrap();
        assert_eq!((c.a, c.b, c.width, c.tested), (29, 31, 2, 16));
    }

    #[test]
    fn asymmetric_digit_widths_and_squares() {
        let a = ladder(7091).unwrap();
        assert_eq!((a.a, a.b, a.width, a.tested), (7, 1013, 1, 3));

        let b = ladder(11099).unwrap();
        assert_eq!((b.a, b.b, b.width, b.tested), (11, 1009, 2, 9));

        let c = ladder(121).unwrap();
        assert_eq!((c.a, c.b, c.width), (11, 11, 2));

        let d = ladder(49).unwrap();
        assert_eq!((d.a, d.b, d.width), (7, 7, 1));
    }

    #[test]
    fn even_numbers_and_multiples_of_five_leave_the_ladder_at_rung_1() {
        let a = ladder(6).unwrap();
        assert_eq!((a.a, a.b, a.tested), (2, 3, 1));

        let b = ladder(15).unwrap();
        assert_eq!((b.a, b.b), (3, 5));

        let c = ladder(1000).unwrap();
        assert_eq!((c.a, c.b), (2, 500));
    }

    #[test]
    fn matches_trial_division_up_to_5000() {
        for n in 4u64..5001 {
            let mut want: Option<(u64, u64)> = None;
            let mut d = 2;
            while d * d <= n {
                if n % d == 0 {
                    want = Some((d, n / d));
                    break;
                }
                d += 1;
            }
            match (ladder(n), want) {
                (None, None) => {}
                (Some(f), Some((a, b))) => assert_eq!((f.a, f.b), (a, b), "n = {n}"),
                (got, expected) => panic!("n = {n}: got {got:?}, expected {expected:?}"),
            }
        }
    }

    #[test]
    fn primes_return_none() {
        assert!(ladder(2).is_none());
        assert!(ladder(3).is_none());
        assert!(ladder(5).is_none());
        assert!(ladder(97).is_none());
        assert!(ladder(101).is_none());
        assert!(ladder(7919).is_none());
    }

    #[test]
    fn the_partner_digit_is_forced() {
        let n: u64 = 899;
        let mut next: Vec<Rung> = Vec::new();
        for x in 0..10 {
            for node in rung1(n) {
                next.push(child(n, node, x));
            }
        }
        assert_eq!(next.len(), 40);
        for node in next {
            assert!(consistent(n, node));
            let mut hits = 0;
            for y in 0..10 {
                let b = (node.b / 10) * 10 + y;
                if (node.a * b) % 100 == n % 100 {
                    hits += 1;
                }
            }
            assert_eq!(hits, 1);
        }
    }

    #[test]
    fn nothing_is_eliminated_so_a_rung_holds_every_unit() {
        assert_eq!(rung_size(1), 4);
        assert_eq!(rung_size(2), 40);
        assert_eq!(rung_size(3), 400);

        let n: u64 = 899;
        for node in rung1(n) {
            assert!(consistent(n, node));
            let kids = grow(n, node);
            assert_eq!(kids.len(), 10);
            let mut prev = 0;
            for kid in kids {
                assert!(consistent(n, kid));
                assert!(kid.a > prev);
                prev = kid.a;
            }
        }
    }

    #[test]
    fn the_walk_costs_ten_times_more_per_digit() {
        assert_eq!(ladder(91).unwrap().tested, 3);
        assert_eq!(ladder(143).unwrap().tested, 9);
        assert_eq!(ladder(899).unwrap().tested, 16);
        assert!(ladder(143).unwrap().tested <= 4 + rung_size(2));
        assert!(ladder(899).unwrap().tested <= 4 + rung_size(2));
    }

    #[test]
    fn stream_matches_ladder_exactly() {
        for n in 4u64..4001 {
            let a = ladder(n);
            let b = ladder_stream(n);
            assert_eq!(
                a.map(|f| (f.a, f.b, f.width, f.tested)),
                b.map(|f| (f.a, f.b, f.width, f.tested)),
                "n = {n}"
            );
        }
    }

    #[test]
    fn wheel_matches_ladder_and_tests_fewer() {
        for wheel in [10u64, 30, 210, 30030] {
            let mut saved = 0u64;
            for n in (4u64..4001).step_by(7) {
                let a = ladder(n).map(|f| (f.a, f.b));
                let b = ladder_wheel(n, wheel).map(|f| (f.a, f.b));
                assert_eq!(a, b, "n = {n}, wheel = {wheel}");
                if let (Some(x), Some(y)) = (ladder(n), ladder_wheel(n, wheel)) {
                    if y.tested < x.tested {
                        saved += 1;
                    }
                }
            }
            if wheel >= 30 {
                assert!(saved > 0, "wheel {wheel} never tested fewer nodes");
            }
        }
    }

    #[test]
    fn lehman_factors_and_rejects_primes() {
        for n in 4u64..4001 {
            // lehman returns *a* factor pair (the probe may find a larger divisor first),
            // so compare against the ladder by "found or not", not by the exact pair.
            match (lehman(n), ladder(n)) {
                (None, None) => {}
                (Some(f), Some(g)) => {
                    assert_eq!(f.a * f.b, n, "n = {n}");
                    assert!(1 < f.a && f.a <= f.b, "n = {n}");
                    assert_eq!(n % g.a, 0);
                }
                (f, g) => panic!("n = {n}: lehman {:?} vs ladder {:?}", f, g),
            }
        }
        for n in [1009u64 * 1013, 10007 * 10009, 99991 * 99989, 1009 * 1000003] {
            let f = lehman(n).unwrap();
            assert_eq!(f.a * f.b, n);
            assert!(f.a <= f.b);
        }
        for p in [97u64, 101, 7919] {
            assert!(lehman(p).is_none(), "p = {p}");
        }
    }

    #[test]
    fn integer_cube_root() {
        for k in [1u64, 2, 3, 10, 999, 1000, 1001, 100_000, 2_642_245] {
            let k3 = k * k * k;
            assert_eq!(icbrt(k3), k);
            assert_eq!(icbrt(k3 - 1), k - 1);
            if k3 < u64::MAX {
                assert_eq!(icbrt(k3 + 1), k);
            }
        }
        assert_eq!(icbrt(0), 0);
    }

    #[test]
    fn sieve_ladder_matches_ladder_and_tests_fewer() {
        for n in 4u64..4000 {
            let a = ladder_sieve(n).map(|f| (f.a, f.b));
            let b = ladder(n).map(|f| (f.a, f.b));
            assert_eq!(a, b, "n = {n}");
        }
        // 1009 * 1013: the sieve tries the 167 primes in [5, 1009]; the 30030 wheel 404
        let s = ladder_sieve(1009 * 1013).unwrap();
        assert_eq!((s.a, s.b, s.width, s.tested), (1009, 1013, 4, 167));
        let w = ladder_wheel(1009 * 1013, 30030).unwrap();
        assert_eq!(w.tested, 404);
        assert!(s.tested < w.tested);
    }

    #[test]
    fn lehman_probe_finds_close_pairs_cheaply() {
        // a close pair is found by the probe at k = 1, before the trial division runs
        let n = 1_000_000_007u64 * 1_000_000_009;
        let f = lehman(n).unwrap();
        assert_eq!(f.a * f.b, n);
        assert!(f.tested < 1000, "tested = {}", f.tested);
        // the probe budget is bounded for any n
        assert!((1..=4096).contains(&probe_kmax(n)));
        assert!((1..=4096).contains(&probe_kmax(u64::MAX)));
        assert!(lehman(97).is_none());
    }

    #[test]
    fn lehman_handles_large_inputs() {
        // isqrt(n)^3 leaves u64 above n ~ 7e12, so the cube root must be computed in u128.
        let n = 3_000_017u64 * 3_000_019;
        let f = lehman(n).unwrap();
        assert_eq!(f.a * f.b, n);
        // A factor just above cbrt(n): the worst case for Lehman's window.
        let m = 1_000_003u64 * 1_000_000_000_039;
        let g = lehman(m).unwrap();
        assert_eq!((g.a, g.b), (1_000_003, 1_000_000_000_039));
    }

    #[test]
    fn streaming_ladder_matches_the_walk() {
        for n in 4u64..4000 {
            assert_eq!(ladder(n), ladder_walk(n), "n = {n}");
        }
        for n in [1009u64 * 1013, 10007 * 10009, 1009 * 1000003, 99991 * 99989] {
            assert_eq!(ladder(n), ladder_walk(n), "n = {n}");
        }
        assert_eq!(ladder(889), Some(Factor { a: 7, b: 127, width: 1, tested: 3 }));
        assert_eq!(walk_cost(29), (2, 16));
        assert_eq!(walk_progress(29), (2, 12, 40));
        assert_eq!(walk_progress(1), (1, 1, 4));
        assert_eq!(walk_progress(999_999_999), (9, 400_000_000, 400_000_000));
        assert_eq!(walk_progress(1_000_000_007), (10, 400_000_003, 4_000_000_000));
        assert_eq!(walk_cost(1009), (4, 848));
    }

    #[test]
    fn integer_square_root() {
        assert_eq!(isqrt(0), 0);
        assert_eq!(isqrt(1), 1);
        assert_eq!(isqrt(99), 9);
        assert_eq!(isqrt(100), 10);
        assert_eq!(isqrt(101), 10);
        assert_eq!(isqrt(u64::MAX), 4_294_967_295);
    }

    #[test]
    fn rung_arithmetic_stays_inside_u128() {
        // The top rung for a u64 input: the product is near 10^20, past u64.
        let n = u64::MAX;
        let node = Rung { width: 9, a: 999_999_999, b: 290_448_385 };
        assert!(consistent(n, node));
        let kid = child(n, node, 9);
        assert_eq!((kid.width, kid.a, kid.b), (10, 9_999_999_999, 6_290_448_385));
        assert!(consistent(n, kid));
    }
}
