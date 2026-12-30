//! The least-significant-digit ladder: a factor search that guesses the low digits of
//! `a` and `b` from the unit digit up, one digit per rung.
//!
//! On rung `width` a node holds the low `width` digits of each factor, a residue pair
//! `a * b == n (mod 10^width)`. Growing a node picks the next digit of `a`; the next digit
//! of `b` is then forced, because `a` is a unit modulo `10^width`. Every child of every
//! node survives the congruence, so the ladder eliminates nothing: rung `width` always
//! holds `4 * 10^(width - 1)` nodes, the number of units modulo `10^width`.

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
fn isqrt(n: u64) -> u64 {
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

/// The child of `node` whose next digit of `a` is `x`.
///
/// `a` grows to `a + x * 10^width`, and the next digit `y` of `b` is the unique digit with
/// `a * b == n (mod 10^(width + 1))`: `y = (t - x * b) * a^-1 (mod 10)`, where
/// `t = (n - a * b) / 10^width (mod 10)`.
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

pub fn child(n: u64, node: Rung, x: u64) -> Rung {
    child_from(node, &prep(n, node), x)
}

/// The ten children of `node` on the next rung, ascending in `a`.
pub fn grow(n: u64, node: Rung) -> Vec<Rung> {
    let pr = prep(n, node);
    (0..10).map(|x| child_from(node, &pr, x)).collect()
}

/// Factor `n` by walking the digit ladder: start from the four unit digits and grow one
/// digit at a time until a node divides `n`. Returns the smallest factor pair, or `None`
/// when `n` is prime.
///
/// The walk visits every unit modulo `10^width`, so it examines about `4 * 10^(d - 1)`
/// nodes for a factor of `d` digits.
pub fn ladder(n: u64) -> Option<Factor> {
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
