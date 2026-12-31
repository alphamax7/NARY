# 2. The integer square root

The code (`nary.isqrt`, and `isqrt` in the Rust crate) is

```python
if n < 2: return n
x = 1 << ((n.bit_length() + 1) // 2)
while True:
    y = (x + n // x) // 2
    if y >= x: return x
    x = y
```

**Theorem.** For every integer `n ≥ 0` the loop terminates and returns `s = ⌊√n⌋`.

Let `s = ⌊√n⌋`, so `s² ≤ n < (s+1)²`. For `n ≥ 2` write `b` for the bit length of `n` (so `2^{b−1} ≤ n < 2^b`) and `x_0 = 2^{⌈b/2⌉}`.

**Lemma 2.1 (start).** `x_0 > √n`.

*Proof.* `n < 2^b ≤ 2^{2⌈b/2⌉} = x_0²`, because `b ≤ 2⌈b/2⌉`. ∎

**Lemma 2.2 (never undershoots).** For every integer `x ≥ 1`, the iterate `y = ⌊(x + ⌊n/x⌋)/2⌋` satisfies `y ≥ s`.

*Proof.* By AM–GM, `x + n/x ≥ 2√n`. Also `⌊n/x⌋ > n/x − 1`, so

$$
x + \lfloor n/x \rfloor > 2\sqrt{n} - 1 \ge 2s - 1 .
$$

The left side is an integer, hence it is `≥ 2s`, and `y = ⌊(x + ⌊n/x⌋)/2⌋ ≥ s`. ∎

**Lemma 2.3 (strict decrease above `s`).** If `x > s` then `y < x`.

*Proof.* `x ≥ s+1 > √n`, so `x² > n`, hence `n/x < x` and `⌊n/x⌋ ≤ x−1`. Therefore

$$
y = \Big\lfloor \frac{x + \lfloor n/x \rfloor}{2} \Big\rfloor \le \Big\lfloor \frac{2x-1}{2} \Big\rfloor = x-1 < x .
$$

∎

**Lemma 2.4 (the stopping point is `s`).** At `x = s` the next iterate satisfies `y ≥ x`, so the loop returns `s`.

*Proof.* `n ≥ s²` gives `⌊n/s⌋ ≥ s`, hence `(s + ⌊n/s⌋)/2 ≥ s` and `y ≥ s = x`. ∎

**Proof of the theorem.** By Lemma 2.1, `x_0 > √n ≥ s`. By Lemma 2.3 the sequence is strictly decreasing while `x > s`, and by Lemma 2.2 it never drops below `s`. So it must reach `x = s` after finitely many steps, and Lemma 2.4 stops it there and returns `s`. For `n < 2` the answer is `n` itself, which is `⌊√n⌋`. ∎

**Remark (speed).** For `x > √n`,

$$
x_{i+1} - \sqrt{n} \;=\; \frac{(x_i - \sqrt{n})^2}{2x_i} + O(1) \;\le\; \frac{(x_i - \sqrt{n})^2}{2\sqrt{n}} + O(1),
$$

so once `x_i ≤ 2√n` the error squares every step: the loop takes `O(log b)` iterations in total (about 6 for a 64-bit `n`).

**Where it is used.** `isqrt(n)` bounds the smaller factor (`a ≤ ⌊√n⌋`), sets the digit count `d` of the rung cut in `ladder_cut`, and gives the root bound `X = ⌊√n⌋/r + 1` used by Coppersmith.

## 2.5 The other root helpers

- `isqrt_u128` (Rust, used for `a² − 4kn`) is the same iteration on `u128`; the start
  `2^⌈b/2⌉` fits in `u128` because `b ≤ 128`, and `x + n/x` cannot overflow since
  `x ≤ 2^64`.
- `isqrt_big(&BigInt)` (Newton on `BigInt`) is the same iteration: Lemma 2.1 gives the
  start from `bits()`, Lemma 2.2 the floor bound, and the argument is unchanged.
- `icbrt` (Rust, floor of the cube root) is a binary search on `[0, 2^22]` (`2^22 >
  cbrt(2^64)`), testing `cube(mid) ≤ n` in `u128` — the predicate is monotone in `mid`, so
  the last `mid` that passes is `⌊∛n⌋`; `icbrt_ceil` adds one unless `c³ = n`.
- The Python `_icbrt` is Newton on `x ↦ (2x + n/x²)/3` from `2^⌈b/3⌉`, with the same
  "never undershoots" argument (`(2x + n/x²)/3 ≥ ∛n` by AM–GM).
