# 4. Howgrave-Graham: a small root from a short polynomial

This is the lemma and the lattice that `coppersmith_lsb` builds.

## 4.1 The lemma

**Lemma 4.1 (Howgrave-Graham).** Let `h(x) = Σ_{i=0}^{n−1} h_i x^i ∈ Z[x]` and let `x₀ ∈ Z`
satisfy `h(x₀) ≡ 0 (mod b^m)` for some positive integer `b`. If

$$
\lVert h(xX)\rVert \;:=\; \sqrt{\sum_{i} (h_i X^i)^2} \;<\; \frac{b^m}{\sqrt{n}},
$$

then `h(x₀) = 0` over the integers.

*Proof.* By Cauchy–Schwarz,

$$
|h(x_0)| = \Bigl|\sum_i h_i x_0^i\Bigr|
\;\le\; \sum_i |h_i|\,X^i
\;\le\; \sqrt{n}\,\sqrt{\sum_i (h_i X^i)^2}
\;<\; b^m .
$$

So `b^m` divides `h(x₀)` and `|h(x₀)| < b^m`, hence `h(x₀) = 0`. ∎

So: **a polynomial whose scaled coefficient vector is short enough vanishes at `x₀` as an
integer polynomial**, and an integer root can be read off by a gcd.

## 4.2 The lattice

Let `N` be composite, `b | N` with `b ≥ N^β`, `f(x) ∈ Z[x]` monic of degree `δ = 1`, and
`f(x₀) ≡ 0 (mod b)` with `|x₀| ≤ X`. Fix `m ≥ 1` and `t ≥ 0` and set

$$
g_i(x) = N^{m-i} f(x)^i \quad (i = 0,\dots,m-1),
\qquad
h_j(x) = x^{j} f(x)^{m} \quad (j = 0,\dots,t-1).
$$

**Lemma 4.2 (vanishing modulo `b^m`).** Every `g_i` and `h_j` satisfies `g_i(x₀) ≡ h_j(x₀) ≡ 0 (mod b^m)`.

*Proof.* `b^{m−i} | N^{m−i}` because `b | N`, and `f(x₀)^i ≡ 0 (mod b^i)` because
`f(x₀) ≡ 0 (mod b)`. Multiplying, `b^{m−i}·b^i = b^m` divides `N^{m−i} f(x₀)^i`. For `h_j`,
`f(x₀)^m ≡ 0 (mod b^m)` and `x₀^j` is an integer. ∎

Let `L` be the lattice spanned by the coefficient vectors of `g_i(xX)` and `h_j(xX)` in the
basis `1, x, …, x^{m+t−1}` — i.e. row `(a_0, …, a_{m+t−1})` for the polynomial `Σ a_s x^s`.

**Lemma 4.3 (shape of the basis).** With `f(x) = x + c` the basis is triangular:

- row `g_i` has degree `i` and leading coefficient `N^{m−i} X^i`, for `i = 0,…,m−1`;
- row `h_j` has degree `m + j` and leading coefficient `X^{m+j}`, for `j = 0,…,t−1`.

Hence the lattice has dimension `m + t` and

$$
\det(L) \;=\; \prod_{i=0}^{m-1} N^{m-i} X^{i} \;\cdot\; \prod_{j=0}^{t-1} X^{m+j}
\;=\; N^{m(m+1)/2}\, X^{m(m-1)/2 \;+\; tm \;+\; t(t-1)/2}.
$$

*Proof.* `f` is monic of degree 1, so `f^i` is monic of degree `i` and `f^m` is monic of
degree `m`; multiplying by `x^j` raises the degree to `m+j`. The degrees
`0,1,…,m−1` (the `g_i`) and `m,…,m+t−1` (the `h_j`) are all distinct, so the coefficient
matrix is triangular and its determinant is the product of the diagonal entries. The
exponents: `Σ_{i<m}(m−i) = m(m+1)/2`, `Σ_{i<m} i = m(m−1)/2`, `Σ_{j<t}(m+j) = tm + t(t−1)/2`. ∎

## 4.3 The bound

**Theorem 4.4 (Howgrave-Graham).** Let `b ≥ N^β`. If

$$
X \;<\; N^{\beta^2/\delta} \quad (\delta = 1:\ X < N^{\beta^2}),
$$

then for `m` large enough and `t = ⌊m(1/β − 1)⌋` the two shortest vectors of the LLL-reduced
basis give polynomials that both vanish at `x₀` over `Z`.

*Proof.* By Theorem 3.4 the shortest reduced vector `v_1` satisfies

$$
\lVert v_1\rVert \;\le\; 2^{(m+t-1)/4}\,\det(L)^{1/(m+t)} .
$$

Put `t = c\,m`. Then

$$
\det(L)^{1/(m+t)}
= N^{\frac{m(m+1)}{2(m+t)}}\, X^{\frac{m(m-1)/2 + tm + t(t-1)/2}{m+t}}
\;\approx\; N^{\frac{m}{2(1+c)}}\, X^{\frac{c + 1/2 + c^2/2}{1+c}} .
$$

The Howgrave-Graham condition `‖v_1‖ < b^m/√(m+t)` therefore holds, for large `m`, when

$$
\frac{1}{2(1+c)}\log N + \frac{c + 1/2 + c^2/2}{1+c}\log X \;<\; \beta \log N ,
$$

i.e.

$$
\log X \;<\; \frac{2\beta(1+c) - 1}{c^2 + 2c + 1}\,\log N
\;=\; \frac{2\beta u - 1}{u^2}\,\log N \qquad (u = 1+c) .
$$

Maximising over `u ≥ 1`: the derivative vanishes at `u = 1/β`, where the value is
`2β·β − β² = β²`. So `c = 1/β − 1`, i.e. `t = m(1/β − 1)`, and the bound is `X < N^{β²}`. ∎

**Consequence for a balanced semiprime (`β = 1/2`).** Then `t = m(1/β − 1) = m`, which is
what the code builds, and the exponent is

$$
\frac{(m-1)}{2(2m-1)} \;\to\; \frac{1}{4}
\qquad
\left(
m=3:\ 0.200,\quad m=5:\ 0.222,\quad m=10:\ 0.237
\right).
$$

That is why `coppersmith_lsb` tries `m = 3` first and falls back to `m = 5`: a root bound
`X` at `N^{0.2}` or below is caught by the small lattice, and a tighter one needs the larger.

## 4.4 Reading the root

If `v_1` and `v_2` both satisfy the norm bound, they both vanish at `x₀`, so

$$
g(x) = \gcd\bigl(v_1(x),\, v_2(x)\bigr) \;\text{ in } \mathbb{Q}[x]
$$

is divisible by `(x − x₀)`. When the gcd is linear, `x₀ = −g_0/g_1` is read off directly; the
code requires a linear gcd with an integer root and then **verifies** `n mod (p₀ + r·x₀) == 0`
before returning, so a wrong root is rejected rather than trusted.
