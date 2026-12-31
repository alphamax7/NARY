# 6. Lehman's method, the wheel, and the quadratic-residue sieve

This is what `lehman(n)` and `ladder_wheel(n, wheel)` in `src/lib.rs` do.

## 6.1 The Lehman window is `n^(1/6)/(4√k)`

**Theorem 6.1 (Lehman 1974).** Let `n` be odd and composite, with no prime factor `≤ n^(1/3)`.
Let `p` be the smallest prime factor, `q = n/p` (`p ≤ q`, `p > n^(1/3)`). Then there are integers
`k, a, b` with

$$
1 \le k \le \lceil n^{1/3} \rceil,
\qquad
a^2 - 4kn = b^2,
\qquad
0 \le a - 2\sqrt{kn} \le \frac{n^{1/6}}{4\sqrt{k}} .
$$

*Proof.* Put `k = ⌈q/p⌉`. Since `p > n^(1/3)`, `q/p = n/p² < n^{1/3}`, so `k ≤ n^{1/3}` (up to
the ceiling). Set

$$
a = kp + q, \qquad b = kp - q \ge 0 .
$$

Then

$$
a^2 - 4kn = (kp+q)^2 - 4kpq = (kp - q)^2 = b^2 .
$$

For the distance to `2√(kn)`,

$$
a - 2\sqrt{kn} = (\sqrt{kp} - \sqrt{q})^2 = \frac{(kp-q)^2}{(\sqrt{kp}+\sqrt{q})^2} .
$$

By the choice of `k`, `0 ≤ kp − q < p`. And `(√(kp)+√q)² ≥ 4√(kpq) = 4√(kn)` (AM–GM). Hence

$$
a - 2\sqrt{kn} \le \frac{p^2}{4\sqrt{kn}} \le \frac{n^{2/3}}{4\sqrt{k}\sqrt{n}} = \frac{n^{1/6}}{4\sqrt{k}} ,
$$

using `p ≤ n^{1/3}`. ∎

**Corollary 6.2 (the algorithm).** For each `k = 1..⌈n^(1/3)⌉` and each integer `a` in
`[2√(kn), 2√(kn) + n^(1/6)/(4√k)]`, test whether `a² − 4kn` is a perfect square `b²`. The true
`(k, a, b)` of Theorem 6.1 is inside that window, and `gcd(a + b, n)` is a proper divisor.

*Proof.* The window contains the true `a` by the theorem. For the gcd: `p | n` and `p | a + b`
(since `a + b = 2kp`), so `p | gcd(a+b, n)`. It is proper because `n | a + b` would mean
`q | 2k`; with `k ≤ q/p + 1 ≤ q/3 + 1` that forces `q ≤ 6`, i.e. `n ∈ {9, 15, 25}`, where a
direct check gives `gcd = 3, 3, 5` — proper in every case. ∎

**The code uses the tight window.** `src/lib.rs` sets `n6 = n^(1/6)` and scans
`span = n6/(4√k)` values of `a` per `k`, which is exactly Theorem 6.1. The total number of `a`
values scanned over all `k` is about `n^(1/6)·√(n^{1/3})/2 = n^(1/3)/2`. Measured on
`n = 1 000 003 × 1 000 000 000 039` (an odd semiprime whose factor sits just above `cbrt(n)`,
the worst case for Lehman): 1.94 s with the older `n^(1/4)` window, 0.29 s with `n^(1/6)`.

## 6.2 The sieve is per-`a`, and it is lossless

**Lemma 6.3.** If `a² − 4kn = b²` for integers `a, b`, then for every prime `r`,
`(a² − 4kn) mod r` is a quadratic residue mod `r` (zero included).

*Proof.* `a² − 4kn = b²`, so `(a² − 4kn) ≡ b² (mod r)`. ∎

So a prime `r` may only *reject* an `a` whose residue is a non-residue mod `r`; it can never
reject the true `a`. The code precomputes the set of quadratic residues for each `r` in
`SIEVE_PRIMES` and checks `(a² − 4kn) mod r ∈ QR(r)`.

**Lemma 6.4 (a whole `k` cannot be skipped).** The condition "`4kn` is a quadratic residue mod
`r`" is *not* implied by the existence of a solution: `a² − b² = 4kn` with `a − b` and `a + b`
covering every residue mod an odd prime. Counterexample: `n = 15`, `k = 3`, `a = 14`, `b = 4`
gives `196 − 180 = 16`, while `4kn = 180 ≡ 5 (mod 7)` and `5` is a non-residue mod 7. Skipping
`k` on that test loses `n = 15`, `21`, `33`, `35`, `39`, …

**Lemma 6.5 (a prime dividing `c = 4kn` filters nothing).** If `r | 4kn` then
`a² − 4kn ≡ a² (mod r)`, a square for every `a`, so the check can be skipped for that `r`.

## 6.3 The wheel

**Lemma 6.6 (density).** For a modulus `W = p₁⋯p_j` (square-free), the number of residues in
`[1, W)` coprime to `W` is `φ(W) = ∏(p_i − 1)`, and the density is `φ(W)/W = ∏(1 − 1/p_i)`:

| `W` | `φ(W)` | density |
|---|---|---|
| 10 | 4 | 0.400 |
| 30 | 8 | 0.267 |
| 210 | 48 | 0.229 |
| 30030 = 2·3·5·7·11·13 | 5760 | 0.192 |

*Proof.* Chinese remainder theorem: `(Z/W)^× ≅ ∏ (Z/p_i)^×`, so `|(Z/W)^×| = ∏(p_i − 1)`. ∎

**Lemma 6.7 (the wheel misses its own primes).** A wheel `W` visits only numbers coprime to
`W`, so it never visits any prime `p | W`. Therefore `p` must be trial-divided first, or
`ladder_wheel(39, 30)` would report `39` as prime instead of returning `3`.

**Lemma 6.8 (wheel cost).** The candidates of a wheel `W` are a subset of the odd numbers
(density 0.5) when `2 | W`, so the number of tests is `φ(W)/W / (1/2) = 2φ(W)/W` times the odd
trial division: `0.53×` for `W = 30`, `0.46×` for 210, `0.38×` for 30030.

*Proof.* Direct from Lemma 6.6: `0.267/0.5`, `0.229/0.5`, `0.192/0.5`. ∎

## 6.4 Trial division to `cbrt(n)` is part of the theorem

Theorem 6.1 assumes no prime factor `≤ n^(1/3)`. So `lehman` trial-divides to `⌊n^(1/3)⌋`
first (binary-search `icbrt`) and then runs `k = 1..⌈n^(1/3)⌉`. With that step the loop is
complete: a composite `n` either has a factor `≤ ⌊n^(1/3)⌋`, caught by the trial division, or
has `p > n^(1/3)` and falls under Theorem 6.1. A `None` from the loop therefore means `n` is
prime.

## 6.5 The probe: a partial `k` range is sound

**Lemma 6.9 (soundness of a partial range).** For any `n` and any range `k ∈ [k₀, k₁]`, if
the search finds `a, b` with `a² − 4kn = b²` and `1 < gcd(a+b, n) < n`, that gcd is a
factor of `n`.

*Proof.* `gcd(a+b, n)` always divides `n`; the check `1 < g < n` discards the trivial
cases. ∎

**Corollary 6.10.** The probe `k = 1..probe_kmax(n)` may return a divisor on any input, but
it is complete only for close pairs (small `k`); after the trial division has removed all
factors `≤ cbrt(n)` the remaining range `k = probe_kmax(n)+1 .. ceil(cbrt(n))` is complete
by Theorem 6.1. The probe budget (`PROBE_K = 4096` multipliers, `PROBE_X = 200 000`
candidates) bounds its cost for any `n`.
