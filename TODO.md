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
5. **Streaming ladder** (report item 1) — `ladder_stream(n)`: rung `k` is the ascending list
   of units mod `10^k`, so the walk needs O(1) memory; same answers and same `tested` counts
   as `ladder` (tested on 4..4000).
6. **Wheel** (report item 2) — `ladder_wheel(n, wheel)`: tests only numbers coprime to a
   wheel (10, 30, 210, 30030), after trial-dividing the wheel's own primes.
7. **Lehman with a sieve** (report item 4) — `lehman(n)`: deterministic `O(n^(1/3))`, the
   `a^2 - 4kn = b^2` search filtered by 20 primes (a QR table per prime).
8. **Smooth modulus for `ladder_cut`** — `smooth_modulus(n, limit)` picks a smooth
   `r >= n^(1/4)` minimising `(c_LLL(m)+1)*phi(r)`; at 24 digits it gives 1.38e6 candidates
   against 4e6 for `10^k`.

## Remaining

- **Tighten the Lehman window to `n^(1/6)/(4√k)`** — proved in `proof/06-lehman.md` §6.1;
  the Rust `lehman` still uses the wider `n^(1/4)` window (correct, ~15× more candidates at 60-bit n).

- **Incremental LLL update** — `lll()` recomputes Gram–Schmidt for all rows `i >= k-1` after
  each swap; the textbook update is O(n) per swap.
- **Pollard–Strassen** — the deterministic `N^(1/4+o(1))` method that is the better answer
  to "deterministic factoring" than ladder + Coppersmith.
- **Literature note** — Hittmeir `N^(2/9+o(1))`, Harvey `O(N^(1/5) log^(16/5) N)`: the
  deterministic exponent has moved past 1/4; nary's `1/3` is not competitive.

## Superseded by the report

- **Bit rungs (base 2)** — subsumed by the wheel: 0.5 density vs 0.192 for a 30030 wheel.
- **Benchmark `c_node` and `c_LLL` in Rust** — still open, but the Python ratio `5·10^4`
  is what the cost model uses.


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
