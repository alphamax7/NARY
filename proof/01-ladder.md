# 1. The digit ladder

`n` is odd and not divisible by 5, so `gcd(n, 10) = 1`.

## 1.1 Rungs and units

**Definition (rung).** For `k ≥ 1` let `U_k = {a ∈ {0,…,10^k−1} : gcd(a,10) = 1}` and

$$
R_k = \{(a,b) \in U_k \times U_k : a\,b \equiv n \pmod{10^k}\}.
$$

A node of the ladder is a pair `(a, b) ∈ R_k`, tagged with `width = k`.

**Lemma 1.1 (size of `U_k`).** `|U_k| = 4 · 10^(k−1)`.

*Proof.* A residue mod `10^k` is a unit iff its last digit is in `{1,3,7,9}`: `gcd(a,10) = 1` iff `gcd(a,2) = gcd(a,5) = 1`, and the last digit decides both. There are 4 choices for the last digit and `10^(k−1)` prefixes. ∎

**Lemma 1.2 (the partner is forced).** For every `a ∈ U_k` there is exactly one `b ∈ U_k` with `ab ≡ n (mod 10^k)`, namely

$$
b \equiv n\,a^{-1} \pmod{10^k}.
$$

Hence `|R_k| = |U_k| = 4 · 10^(k−1)`: a node is determined by its `a`.

*Proof.* `U_k` is a group under multiplication mod `10^k` (it is the unit group of the ring `Z/10^k`), so `a` has a unique inverse `a⁻¹` in `U_k`. Then `b = n a⁻¹` is the only solution of `ab ≡ n`, and it lies in `U_k` because `n` and `a⁻¹` are units. ∎

## 1.2 Growth: the next digit of `b` is forced

Given a node `(a, b) ∈ R_k` and a digit `x ∈ {0,…,9}`, define

$$
a' = a + x\,10^k .
$$

Since `10^k ≡ 0 (mod 10)` for `k ≥ 1`, `a' ≡ a (mod 10)`, so `a' ∈ U_{k+1}`. By Lemma 1.2 there is a unique `b' ∈ U_{k+1}` with `a'b' ≡ n (mod 10^(k+1))`; the claim is that `b'` has the form `b + y·10^k` with `y` given by a mod-10 formula.

**Lemma 1.3 (forced digit).** Let `(a,b) ∈ R_k`, `k ≥ 1`, `x ∈ {0,…,9}`, `a' = a + x·10^k`. Put

$$
t \equiv \frac{n - ab}{10^k} \pmod{10}
\qquad\text{and}\qquad
y \equiv (t - x b)\,a^{-1} \pmod{10},
$$

both read modulo 10 (the division is exact because `ab ≡ n (mod 10^k)`). Then

$$
b' = b + y\,10^k \in U_{k+1}
\qquad\text{and}\qquad
a'\,b' \equiv n \pmod{10^{k+1}} .
$$

*Proof.* Expand:

$$
a'b' = (a + x10^k)(b + y10^k) = ab + (ay + bx)10^k + xy\,10^{2k}.
$$

Since `k ≥ 1`, `2k ≥ k+1`, so `10^{2k} ≡ 0 (mod 10^{k+1})`. The condition `a'b' ≡ n (mod 10^{k+1})` is therefore

$$
ab + (ay + bx)10^k \equiv n \pmod{10^{k+1}}
\iff
ay + bx \equiv \frac{n - ab}{10^k} = t \pmod{10},
$$

using `ab ≡ n (mod 10^k)` to divide by `10^k`. As `a` is a unit modulo 10 (`a ∈ {1,3,7,9}`), this congruence has the unique solution `y ≡ (t − xb)a⁻¹ (mod 10)`, and `0 ≤ y ≤ 9`. ∎

**Remark (how the code computes `t` without negative numbers).** The implementation uses

$$
t = \Bigl(\bigl(n \bmod 10^{k+1} + 10^{k+1} - (ab \bmod 10^{k+1})\bigr) \bmod 10^{k+1}\Bigr) \big/ 10^k,
$$

which is `(n − ab)/10^k mod 10` because `n − ab` is a multiple of `10^k` and the outer reduction only adds a multiple of `10^{k+1}`.

## 1.3 The tree

**Lemma 1.4 (ten children, and they are all of the next rung).** Every node of `R_k` has exactly ten children in `R_{k+1}` (one per digit `x`), the children are distinct, and every node of `R_{k+1}` is a child of exactly one node of `R_k`, namely of its reduction `(a mod 10^k, b mod 10^k)`.

*Proof.* The map `(a,b,x) ↦ a + x·10^k` is a bijection between `R_k × {0,…,9}` and `U_{k+1}`: given `a' ∈ U_{k+1}`, `x = ⌊a'/10^k⌋` and `a = a' mod 10^k ∈ U_k` are unique. By Lemma 1.3 the partner `b'` is then determined, and by Lemma 1.2 `b' mod 10^k` is the partner of `a`, so the parent of `(a',b')` is the node whose `a` is `a' mod 10^k`. Counting: `10|R_k| = 10·4·10^{k−1} = 4·10^k = |R_{k+1}|`. ∎

**Corollary 1.5 (nothing is eliminated).** Every node the ladder generates satisfies `a b ≡ n (mod 10^k)`; the test `consistent(n, node)` is true for all of them. The ladder grows a full 10-ary tree of depth `k` with `4·10^{k−1}` nodes on rung `k`.

## 1.4 What the walk finds

Let `a* = min{a > 1 : a | n}` — the smallest prime factor — and let `d` be the number of decimal digits of `a*`.

**Lemma 1.6 (the walk reaches `a*`).** For `k = 1,…,d` let `a_k = a* mod 10^k`. Then `(a_k, b_k) ∈ R_k` with `b_k = n·a_k⁻¹ mod 10^k`, the sequence `(a_1,b_1),…,(a_d,b_d)` is a root-to-node path in the tree, and `a_d = a*`.

*Proof.* `a*` is a prime not 2 or 5, so `gcd(a*,10) = 1` and `a_k ∈ U_k`. Also `a*·(n/a*) = n` gives `a*·(n a*⁻¹) ≡ n`, and reducing modulo `10^k` gives `a_k b_k ≡ n (mod 10^k)`, so `(a_k,b_k) ∈ R_k`. For the path: `a_k = a_{k+1} mod 10^k` and `b_k = b_{k+1} mod 10^k` (both are reductions of the same integers), so `(a_{k+1},b_{k+1})` is the child of `(a_k,b_k)` with digit `x = ⌊a_{k+1}/10^k⌋` (Lemma 1.4). Finally `0 < a* < 10^d` gives `a_d = a*`. ∎

**Lemma 1.7 (the first hit is the smallest factor).** The walk tests rungs in increasing `k` and, inside a rung, nodes in increasing `a`. The first node that divides `n` has `a = a*`.

*Proof.* Suppose a node with `a` dividing `n`, `1 < a ≤ ⌊√n⌋`, is reached before the node `a*`. Then `a` has `d' ≤ d` digits, so it appears in rung `d'` (as `a mod 10^{d'} = a`) and that rung is visited before rung `d` if `d' < d`. If `d' = d`, both nodes are in rung `d` and `a < a*` would contradict the minimality of `a*`. ∎

**Lemma 1.8 (termination, and primes).** If `n` is prime the walk returns `None`.

*Proof.* After rung `k` the loop returns `None` as soon as `10^k > ⌊√n⌋`. At that point every `a ∈ U_k` has been tested (rungs `1,…,k` contain every unit modulo `10^k`), and every integer `a` with `1 < a ≤ ⌊√n⌋ < 10^k` and `gcd(a,10) = 1` is one of them. So no divisor exists. (An even `n` returns `2` and a multiple of 5 not divisible by 3 returns `5` before the walk starts; if `3 | n` the walk finds `3` at rung 1.) ∎

## 1.5 Cost

**Lemma 1.9 (node count).** A walk that ends on rung `d` tests

$$
\sum_{k=1}^{d} 4\cdot 10^{k-1} = \frac{4\,(10^{d}-1)}{9}
$$

nodes.

*Proof.* Lemma 1.2 gives `|R_k| = 4·10^{k−1}`; the walk tests each node of each rung once. The geometric sum is `4(10^d − 1)/9`. ∎

**Corollary 1.10 (worst case).** Since `10^{d−1} ≤ a* < 10^d`,

$$
\frac{4}{9}\,a^* \;<\; \frac{4(10^{d}-1)}{9} \;\le\; \frac{40}{9}\,a^* \;\le\; \frac{40}{9}\sqrt{n}.
$$

So the ladder is trial division up to a constant: `Θ(a*) = Θ(√n)` when `a*` is of the size of `√n`.

**Corollary 1.11 (why the cut at `⌈d/2⌉` matters).** Rung `k` alone holds `4·10^{k−1}` nodes. With `k = ⌈d/2⌉` that is `Θ(10^{d/2}) = Θ(n^{1/4})` candidates instead of `Θ(10^d) = Θ(n^{1/2})` — the square root of the work, at the price of one lattice reduction per candidate (see [05](05-coppersmith-lsb.md)).

## 1.6 Streaming the rungs

**Corollary 1.12 (`ladder_stream`).** Rung `k` lists the units modulo `10^k` in ascending
order, so the walk can be enumerated in place with `O(1)` memory, testing exactly the same
numbers in the same order as `ladder` — hence the same `tested` count.

*Proof.* Rung 1 is `1, 3, 7, 9 = U_1` in ascending order. If rung `k` lists `U_k` ascending,
then rung `k+1` — generated with the digit `x` in the outer loop and the node in the inner
loop — is the concatenation of the blocks `x·10^k + U_k` for `x = 0..9`; each block is
ascending, and block `x` lies entirely below block `x+1`. By Lemma 1.4 the result is all of
`U_{k+1}`. So the enumeration `for a in 1..10^k with gcd(a,10) = 1` visits the same sequence. ∎

## 1.7 Wheels and Lehman

`ladder_wheel` replaces "units modulo 10" by "numbers coprime to a wheel `W`", and `lehman`
is a different algorithm entirely; both are proved in [06-lehman.md](06-lehman.md)
(density `φ(W)/W`, the wheel's own primes being trial-divided first, and the Lehman window
`n^(1/6)/(4√k)`).

**Corollary 1.13 (closed-form `tested`, `walk_cost`).** When the walk first divides `n` at
`a` (a unit, `d = digits(a)`), the number of nodes it has examined is

$$
\text{tested} = \frac{4\left(10^{d-1} - 1\right)}{9} + 4\left\lfloor \frac{a}{10} \right\rfloor + \operatorname{pos}(a \bmod 10),
$$

where `pos` is the 1-based place of the last digit in `(1, 3, 7, 9)`.

*Proof.* Rungs `1..d−1` are fully walked: `Σ_{k=1}^{d-1} 4·10^{k−1} = 4(10^{d−1}−1)/9`
nodes. In rung `d`, the units below `a` are the `4⌊a/10⌋` units of the earlier decades
`0..⌊a/10⌋−1` plus the `pos(a mod 10) − 1` smaller unit digits of `a`'s own decade, and `a`
itself is the next node. ∎

## 1.8 The prime sieve is lossless (`ladder_sieve`)

**Lemma 1.14.** The smallest divisor `a* > 1` of `n` is prime, so testing only prime
candidates finds the same answer as testing every unit.

*Proof.* If `a* = uv` with `1 < u, v < a*`, then `u | a* | n` and `u < a*`, contradicting the
minimality of `a*`. ∎

**Corollary 1.15.** `ladder_sieve` (a segmented sieve over `[5, isqrt(n)]`, one division per
prime) returns the same factor pair as `ladder`, with `tested` counting the primes tried
instead of the units. The candidate density is `1/ln X` against `0.4` for the units mod
`10^k` and `φ(W)/W = 0.192` for the 30030 wheel: 2.4× fewer tests at `X = 1009`
(167 vs 404), 4.2× at `X = 10^9` (50.8M vs 213M). The marking cost is `X ln ln X` cheap
operations, which is why the wheel still wins in wall time at these sizes (2.24 s vs
0.56 s at `10^9`).

## 1.9 `walk_progress`: the position inside a rung

`walk_progress(a) = (width, position, rung size)` with `position = walk_cost(a) − 4(10^(width−1)−1)/9`
and `rung size = 4·10^(width−1)`: the position counts from the start of `a`'s own rung, so
`1 ≤ position ≤ rung size`. The progress callback (`ladder_with`, `ladder_big_with`) reports
this triple; reporting the cumulative `walk_cost` against the rung size would exceed 100%.
