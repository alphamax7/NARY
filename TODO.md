# TODO

Open work on `nary`, with the evidence behind each item. The cost model used below is

$$
T(m) \;=\; \bigl(c_{\text{LLL}}(m) + c_{\text{node}}\bigr)\cdot 4\cdot 10^{k(m)-1},
\qquad k(m) = \lceil e(m)\cdot D\rceil,
\qquad e(m) = \frac{m}{4m-2},
\qquad D = \log_{10} N .
$$

Measured in this repo (Python): `c_node ≈ 1 µs`, `c_LLL(m=3) ≈ 0.05 s`, so
`c_LLL / c_node ≈ 5·10^4`.

## Worth doing

1. **Hoist `t` out of `child()`.** `t = (n − ab)/10^k mod 10` does not depend on the child
   digit `x`, yet `child()` recomputes `node.a * node.b` for each of the ten children.
   Compute `t` once per node in `grow()` (Python and Rust). Optionally carry
   `p = ab mod 10^(k+1)` incrementally:
   `p' = p + (a·y + b·x)·10^k (mod 10^(k+2))`.
   No behaviour change; existing tests pin the answers.

2. **Choose `m` from the input size.** With the model above, at 64-bit `N` (`D = 19.3`) the
   minimum is `m = 3`, `k = 6` (`4·10^5` candidates); `m = 2` needs `k = 7` and is worse
   (2.6·10^10 vs 2.0·10^10 node-equivalents). Replace "try 3 then 5" with a table over `D`.

3. **State what `ladder_cut` costs.** The READMEs read as if the cut is the win. At 64-bit
   the plain ladder is 4·10^9 nodes (~4 s in Rust); the cut is 4·10^5 lattices (~10^10
   node-equivalents) — about 5× *slower* with the Python constants. The crossover is around
   `D ≈ 28` (`N ≈ 10^28`). Add a Cost note.

4. **Position the package honestly.** Pollard rho is `O(N^(1/4))` expected with cheap ops and
   beats ladder + Coppersmith at every size; the ladder's niche is a *deterministic* walk
   (`m = 2` gives a deterministic `O(N^(1/3))`, the same class as Lehman's algorithm) and the
   proofs. Say so in README "Limitations"; add a `pollard_rho` for practical use.

5. **Pre-filter pipeline:** wheel (trial division by primes `< 10^6` removes ~96% of random
   inputs: `e^(−γ)/ln 10^6 = 0.041`) → Pollard rho → `ladder_cut`.

6. **Bit rungs (base 2).** Rung `k` holds `2^(k−1)` units and granularity 2 instead of 10:
   on average `0.72·N^e` candidates against `1.56·N^e` for base 10 (~2× fewer). Needs a
   base-parameterised ladder; `proof/05` carries over with `10 → 2`.

7. **Benchmark `c_node` and `c_LLL` in Rust.** The ladder ships in Rust, LLL exists only in
   Python; the ratio `5·10^4` is a Python number.

## Checked and rejected

- **Base `2^32` rungs.** Coarser than base 10 (overshoot up to `2^32` vs `< 10×`), and base
  10 already has the smaller unit fraction (`0.4r` vs `0.5r`).
- **`m = 2` for 64-bit `N`.** A continuous-model artifact; with the discrete rung
  `k = ⌈e(m)·D⌉`, `m = 3` is better at that size.
- **Multi-limb Coppersmith (`N^(3/16)`).** The bivariate form already gives exactly `N^(1/4)`:
  `W = N/r`, `XY < W^(2/3)` ⇒ `r > N^(1/4)`. The second unknown adds no information because
  `q₀ ≡ N·p₀⁻¹ (mod r)` is determined.
- **"Batch Coppersmith" (Cohn–Heninger).** Unverified attribution; every candidate's lattice
  has the same determinant (independent of `c`, Lemma 4.3) but different entries, so a warm
  start is not a straight reuse. Research spike only.

## Open question

Can the LLL constant be driven low enough in Rust to move the crossover below 64-bit?
