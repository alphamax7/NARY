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

## Done

1. **Hoist `t` out of `child()`** — `_prep(n, node)` computes `(10^width, t, a^-1 mod 10, b mod 10)`
   once per node; `grow()` and `_next_rung()` reuse it for all ten children (Python and Rust).
2. **Choose `m` from the input** — `choose_m(n, x_bound)` picks the smallest `m` with
   `theta(m) >= log(X)/log(n) + 0.02`; `ladder_cut` picks it once per rung. Measured:
   `ladder_cut(1009*1013)` 4.7 s → 0.21 s, `ladder_cut(10007*10009)` 6.7 s → 0.02 s.
3. **Cost documented** — `python/README.md` has the model, the 5·10^4 ratio and the `D ≈ 28` crossover.
4. **Positioning** — `nary.rho` adds `factor`, `pollard_rho`, `is_prime`, `primes_below`;
   the README says rho beats ladder + Coppersmith and names the deterministic niche.

## Remaining

- **Bit rungs (base 2).** Rung `k` holds `2^(k−1)` units and granularity 2 instead of 10:
  on average `0.72·N^e` candidates against `1.56·N^e` for base 10 (~2× fewer). Needs a
  base-parameterised ladder; `proof/05` carries over with `10 → 2`.
- **Benchmark `c_node` and `c_LLL` in Rust.** The ladder ships in Rust, LLL exists only in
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
