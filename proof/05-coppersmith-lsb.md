# 5. Coppersmith's LSB theorem, and the ladder cut

## 5.1 The theorem

**Theorem 5.1 (Coppersmith, least-significant-bit form).** Let `N = pq` with primes
`p ≤ q`, and suppose `p ≥ N^β` for some `β ≤ 1/2`. Let `r` be a positive integer with
`gcd(r, N) = 1` and

$$
r \;>\; N^{\beta - \beta^2} .
$$

Then `N` can be factored in time polynomial in `log N` from the value `p₀ = p mod r`.

*Proof.* Write `p = p₀ + r x₀` with `0 ≤ x₀ < p/r`. Then

$$
x_0 \;<\; \frac{p}{r} \;\le\; \frac{N^{\beta}}{N^{\beta - \beta^2}} \;=\; N^{\beta^2} .
$$

Since `gcd(r, N) = 1`, `r` has an inverse modulo `N`; put `c = p₀ r^{-1} mod N` and
`f(x) = x + c`, a monic polynomial of degree 1. Then

$$
f(x_0) \;\equiv\; x_0 + p_0 r^{-1} \;\equiv\; r^{-1}(r x_0 + p_0) \;=\; r^{-1} p \;\equiv\; 0 \pmod{p} ,
$$

so `x₀` is a root of `f` modulo the divisor `b = p ≥ N^β` of `N`, with `|x₀| < N^{β²}`.
Theorem 4.4 with `m` large and `t = ⌊m(1/β − 1)⌋` then recovers `x₀` by lattice reduction on
a lattice of dimension `m + t` whose entries are `O(N^m)`; LLL is polynomial in the
dimension and the bit size, so the whole step is polynomial in `log N`. Finally
`p = p₀ + r x₀`. ∎

**Special case (balanced semiprime, `β = 1/2`).** The condition reads

$$
r \;>\; N^{1/4} .
$$

A balanced `N = pq` has `p ≈ √N`, so `β = 1/2` up to the constant slack, and
`t = m(1/β − 1) = m`, the lattice the code builds (Lemma 4.3).

## 5.2 Where the ladder stops

Let `d` be the number of decimal digits of `s = ⌊√n⌋`, so `10^{d−1} ≤ s < 10^d`, and let

$$
k = \Bigl\lceil \frac{d}{2} \Bigr\rceil, \qquad r = 10^{k}.
$$

**Lemma 5.2 (`r ≥ n^{1/4}`).**

*Proof.* `n < (s+1)^2 ≤ 10^{2d}`, so `n^{1/4} ≤ 10^{d/2} ≤ 10^{⌈d/2⌉} = r`. ∎

**Lemma 5.3 (`X` bounds the root).** Every node `(a, b)` of rung `k` gives a candidate
`p₀ = a`, `r = 10^k`, and the true root `x₀ = (p − p₀)/r` of a factor `p ≤ s` satisfies
`x₀ < X` with `X = ⌊s/r⌋ + 1`.

*Proof.* `0 ≤ x₀ = (p − p₀)/r ≤ (s − p₀)/r < s/r < ⌊s/r⌋ + 1`. ∎

**Lemma 5.4 (the true candidate is on rung `k`).** If `a* ≤ s` is the smallest factor of `n`
with `d*` digits and `d* ≤ k`, then `a*` is a node of rung `k` — the node
`(a* mod 10^k, n·(a* mod 10^k)^{-1} mod 10^k)` — and Coppersmith's step with `p₀ = a* mod 10^k`
recovers `p = a*` by Theorem 5.1.

*Proof.* `a* mod 10^k ∈ U_k` by Lemma 1.1's proof (`a*` is coprime to 10), and the node
exists by Lemma 1.2. `p₀ = a* mod 10^k`, so `a* = p₀ + r·x₀` with `x₀ < X` by Lemma 5.3 and
`r ≥ n^{1/4}` by Lemma 5.2. ∎

## 5.3 The cost

**Lemma 5.5 (candidate count).** Rung `k = ⌈d/2⌉` holds

$$
|R_k| = 4\cdot 10^{k-1} = \Theta\bigl(n^{1/4}\bigr)
\qquad\text{against}\qquad
\sum_{j=1}^{d} |R_j| = \frac{4(10^{d}-1)}{9} = \Theta\bigl(n^{1/2}\bigr)
$$

for the full ladder.

*Proof.* By Lemma 1.2, `|R_k| = 4·10^{k−1}`. From `10^{d−1} ≤ s < 10^d` we get
`10^{(d−1)/2} ≤ s^{1/2} ≤ n^{1/4} < 10^{d/2} ≤ 10^{k}`, so `10^{k−1} = Θ(n^{1/4})`; and
`10^{d−1} ≤ s` gives `10^{d} = Θ(s) = Θ(n^{1/2})`. The sum is `4(10^d − 1)/9` by
Lemma 1.9. ∎

So the cut replaces `Θ(n^{1/2})` cheap divisibility tests by `Θ(n^{1/4})` lattice reductions.
Each reduction is polynomial in `log n` but has a real constant: `2m`-dimensional LLL with
entries of size `O(N^m)`. In the code, `m = 3` costs a few hundredths of a second per
candidate and `m = 5` a couple of seconds, while one ladder node costs microseconds — which
is why `ladder_cut` wins on node count and only wins on wall-clock when the ladder itself
would be astronomical.

## 5.4 What the code does with the theorem

```
d = digits(isqrt(n))          # s = floor(sqrt(n))
k = ceil(d/2) + margin        # rung; margin = 0 by default
r = 10**k
X = isqrt(n)//r + 1
for each node (a, b) of rung k:
    if n % a == 0: return a          # cheap hit
    d = coppersmith_lsb(n, a, r, X)  # Theorem 5.1, m = 3 then 5
    if d: return d
```

- The `margin` argument moves one rung up (`r` grows by 10, `X` shrinks by 10) when the
  root bound is too close to the `N^{1/4}` limit for the lattice constant to fit.
- `coppersmith_lsb` tries `m = 3`, then `m = 5`, because the exponent
  `(m−1)/(2(2m−1))` grows with `m` (Table in [04](04-howgrave-graham.md)).
- A returned candidate is verified (`n mod d == 0`) before it is accepted, so a lattice that
  fails the norm condition costs time, never correctness.
