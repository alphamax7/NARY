# 3. LLL

`lll(basis)` in `python/nary/coppersmith.py` is the classical LLL algorithm with exact
rational arithmetic: Gram–Schmidt over `Q`, size reduction with the nearest integer, and the
Lovász test with `δ = 3/4`.

Let `b_1,…,b_n ∈ Z^m` be linearly independent, `L = Σ Z b_i`, and let `b*_i` be the
Gram–Schmidt vectors with coefficients `μ_{i,j}`:

$$
b_i = b^*_i + \sum_{j<i} \mu_{i,j}\, b^*_j ,
\qquad
\mu_{i,j} = \frac{\langle b_i, b^*_j\rangle}{\langle b^*_j, b^*_j\rangle},
\qquad
\det(L) = \prod_{i=1}^{n} \lVert b^*_i\rVert .
$$

The two conditions the algorithm maintains are

- **(R) size reduced:** `|μ_{i,j}| ≤ 1/2` for all `j < i`;
- **(L) Lovász:** `‖b*_k‖² ≥ (δ − μ_{k,k−1}²)·‖b*_{k−1}‖²` for `k = 2,…,n`.

## 3.1 Termination

For `i = 1,…,n` let

$$
d_i = \det\bigl(\operatorname{Gram}(b_1,\dots,b_i)\bigr) = \prod_{j=1}^{i} \lVert b^*_j\rVert^2 \in \mathbb{Z}_{>0}.
$$

**Lemma 3.1.** The size-reduction step terminates and preserves (L).

*Proof.* Reducing `b_k` against `b_j` replaces `μ_{k,j}` by `μ_{k,j} − q` and leaves `b*_k`
and every `μ_{k,t}` with `t > j` unchanged; after `q = ⌊μ_{k,j}⌉` we have `|μ_{k,j}| ≤ 1/2`.
The loop runs `j = k−1,…,0` once, so it stops, and `b*_k` never changed, so (L) still holds. ∎

**Lemma 3.2.** A swap of `b_{k−1}` and `b_k` (taken when (L) fails) strictly decreases the
tuple `(d_n, d_{n−1}, …, d_1)` in lexicographic order, and leaves `d_i` unchanged for
`i ≥ k` and for `i < k−1`.

*Proof.* For `i ≥ k` the first `i` vectors span the same lattice before and after the swap,
so `d_i` is unchanged. For `i < k−1` the first `i` vectors are unchanged. For `i = k−1`:

$$
d'_{k-1} = d_{k-2}\lVert b'^{*}_{k-1}\rVert^2 ,
\qquad
b'^{*}_{k-1} = b^*_k + \mu_{k,k-1} b^*_{k-1},
$$

so `‖b'*_{k−1}‖² = ‖b*_k‖² + μ_{k,k−1}²‖b*_{k−1}‖²`. Since (L) fails,

$$
\lVert b^*_k\rVert^2 < (\delta - \mu_{k,k-1}^2)\lVert b^*_{k-1}\rVert^2
\;\Longrightarrow\;
\lVert b'^{*}_{k-1}\rVert^2 < \delta \lVert b^*_{k-1}\rVert^2 < \lVert b^*_{k-1}\rVert^2 ,
$$

hence `d'_{k−1} < d_{k−1}`. ∎

**Theorem 3.3 (termination).** The algorithm terminates.

*Proof.* Each iteration either increases `k` or performs a swap. By Lemma 3.2 each swap
strictly decreases the tuple of positive integers `(d_n,…,d_1)` in lexicographic order, so
only finitely many swaps are possible; and `k` is bounded by `n`. ∎

## 3.2 The short-vector bound

**Theorem 3.4 (Lenstra–Lenstra–Lovász).** At termination,

$$
\lVert b_1\rVert \;\le\; 2^{(n-1)/4}\,\det(L)^{1/n} .
$$

*Proof.* With `δ = 3/4` and `|μ_{k,k−1}| ≤ 1/2`, condition (L) reads

$$
\lVert b^*_k\rVert^2 \;\ge\; \Bigl(\tfrac{3}{4} - \tfrac{1}{4}\Bigr)\lVert b^*_{k-1}\rVert^2
= \tfrac{1}{2}\lVert b^*_{k-1}\rVert^2 ,
$$

so by induction `‖b*_1‖² ≤ 2^{k−1}‖b*_k‖²` for every `k`. Multiplying over `k`,

$$
\det(L) = \prod_{k=1}^{n}\lVert b^*_k\rVert
\;\ge\; \prod_{k=1}^{n} \frac{\lVert b^*_1\rVert}{2^{(k-1)/2}}
= \lVert b^*_1\rVert^{n}\,2^{-n(n-1)/4},
$$

hence `‖b_1‖ = ‖b*_1‖ ≤ 2^{(n−1)/4} det(L)^{1/n}`. ∎

**Corollary 3.5 (approximation factor).** `‖b_1‖ ≤ 2^{(n−1)/2} λ_1(L)`, where `λ_1(L)` is the
length of the shortest nonzero lattice vector. The same constant bounds `‖b_i‖` against
`λ_i(L)`, which is the form used for the second vector.

*Proof.* For any nonzero `v = Σ c_i b*_i ∈ L`, some `c_i ≠ 0`; then
`‖v‖ ≥ min_i ‖b*_i‖ ≥ ‖b*_1‖/2^{(n−1)/2}` by `‖b*_1‖² ≤ 2^{i−1}‖b*_i‖²`. ∎

## 3.3 What the implementation does

- The Gram–Schmidt vectors and `μ_{i,j}` are kept as `Fraction`, so every test is exact; the
  entries of the basis stay integers (`b_k ← b_k − q·b_j` with `q = round(μ_{k,j})`).
- After a swap the Gram–Schmidt data is updated in `O(n)`, not recomputed.  With
  `u = μ_{k,k−1}` and `B = B_k + u²·B_{k−1}` (where `B_i = ‖b*_i‖²`):

  $$
  \mu_{k,k-1} \leftarrow \frac{u\,B_{k-1}}{B},\qquad
  B_{k-1} \leftarrow B,\qquad
  B_k \leftarrow \frac{B_{k-1}^{\text{old}}\,B_k^{\text{old}}}{B},
  $$

  the entries `μ_{k,j}, μ_{k−1,j}` are exchanged for `j < k−1`, and for every `i > k`

  $$
  t \leftarrow \mu_{i,k},\qquad
  \mu_{i,k} \leftarrow \mu_{i,k-1} - u\,t,\qquad
  \mu_{i,k-1} \leftarrow t + \mu_{k,k-1}\,\mu_{i,k}.
  $$

  These are the textbook exchange formulas; the `B` and `μ` they produce are the
  Gram–Schmidt data of the swapped basis (verified by the `_reduced` test on random bases).
- `μ_{i,i}` is set to `1`, so the size-reduction update `μ_{k,t} ← μ_{k,t} − q·μ_{j,t}`
  handles `t = j` correctly.
- A basis with linearly dependent rows has `B_i = 0` for some `i`; the code raises
  `ValueError` instead of dividing.
