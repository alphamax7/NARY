# TODO

Open work on `nary`, with the evidence behind each item. The cost model used below is

$$
T(m) \;=\; \bigl(c_{\text{LLL}}(m) + c_{\text{node}}\bigr)\cdot 4\cdot 10^{k(m)-1},
\qquad k(m) = \lceil e(m)\cdot D\rceil,
\qquad e(m) = \frac{m}{4m-2},
\qquad D = \log_{10} N .
$$

Measured in this repo (Python): `c_node ≈ 1 µs`, `c_LLL(m=3) ≈ 0.05 s` (before the
incremental LLL), so `c_LLL / c_node ≈ 5·10^4`.

## Done

1. **Hoist `t` out of `child()`** — `_prep(n, node)` computes `(10^width, t, a^-1 mod 10, b mod 10)`
   once per node; `grow()` and `_next_rung()` reuse it for all ten children (Python and Rust).
2. **Choose `m` from the input** — `choose_m(n, x_bound)` picks the smallest `m` with
   `theta(m) >= log(X)/log(n) + 0.02`; `ladder_cut` picks it once per rung. Measured:
   `ladder_cut(1009*1013)` 4.7 s → 0.21 s, `ladder_cut(10007*10009)` 6.7 s → 0.02 s.
3. **Cost documented** — `python/README.md` has the model, the 5·10^4 ratio and the `D ≈ 28` crossover.
4. **Positioning** — `nary.rho` adds `factor`, `pollard_rho`, `is_prime`, `primes_below`;
   the README says rho beats ladder + Coppersmith and names the deterministic niche.
5. **Streaming ladder** — `ladder_stream(n)`: rung `k` is the ascending list of units mod
   `10^k`, so the walk needs O(1) memory; same answers and same `tested` counts as `ladder`.
6. **Wheel** — `ladder_wheel(n, wheel)`: tests only numbers coprime to a wheel (30, 210,
   30030), after trial-dividing the wheel's own primes.
7. **Lehman with a sieve** — `lehman(n)`: deterministic `O(n^(1/3))`, the `a^2 - 4kn = b^2`
   search filtered by 20 primes; the window is `n^(1/6)/(4√k)` (proof/06 Theorem 6.1),
   measured 1.94 s → 0.29 s on a factor just above `cbrt(n)`.
8. **Smooth modulus for `ladder_cut`** — `smooth_modulus(n, limit)` picks a smooth
   `r >= n^(1/4)` minimising `(c_LLL(m)+1)*phi(r)`; at 24 digits it gives 1.38e6 candidates
   against 4e6 for `10^k`.
9. **Incremental LLL** — `lll()` updates `mu` and `B` in O(n) per swap (textbook exchange
   formulas) instead of recomputing Gram–Schmidt: Coppersmith `m=3` 0.056 s → 0.005 s,
   `m=5` 1.32 s → 0.035 s.
10. **Proofs** — `proof/06-lehman.md` (Lehman window, QR sieve, wheel density) and
    Corollary 1.12 (streaming) added.
11. **Progress bar** — optional tqdm bar: `ladder(progress=True)`, `ladder_cut(progress=True)`,
    `python -m nary --progress N`.

## Remaining

- **Stream the candidate list in `ladder_cut`** — the rung path builds `4·10^(k-1)` `Rung`
  objects and then `cands = [node.a for node in rung]` (measured 77 MB peak at `k = 6`);
  enumerate `a` in `range(1, r)` with `gcd(a, 10) == 1` instead, and make the smooth path a
  generator. The lattice is small (dim `2m`, entries of `m·log N` bits) — the candidate list
  is the memory.
- **Integer-only LLL** — replace `Fraction` with Cohen's integer `d_i`/`λ` formulation.
- **Pollard–Strassen** — the deterministic `N^(1/4+o(1))` method that is the better answer
  to "deterministic factoring" than ladder + Coppersmith.
- **Big-integer backend** — everything is `u64`/`u128` (Rust) or Python ints; a limb
  backend would let the Rust crate take `N` above 64 bits.
- **Benchmark `c_node` and `c_LLL` in Rust** — the `5·10^4` ratio is a Python number.
- **Literature note** — Hittmeir `N^(2/9+o(1))`, Harvey `O(N^(1/5) log^(16/5) N)`: the
  deterministic exponent has moved past 1/4; nary's `1/3` is not competitive.

## Checked and rejected

- **Warm-starting LLL across candidates.** The determinant is independent of `c` (Lemma 4.3)
  but every entry of the rows `f^i = (x + c)^i` depends on `c`; a reduced basis of
  `L(c₁)` is not a reduced basis of `L(c₂)`.
- **Depth-first ladder.** `ladder_stream` already enumerates the same order in O(1) memory;
  DFS would only change the order (and lose "first hit is the smallest factor").
- **Sliding window of short vectors.** LLL needs the whole basis; and the lattice is tiny
  compared with the candidate list.
- **Base `2^32` rungs** and **bit rungs (base 2)** — the wheel dominates both (0.192 density
  for `W = 30030`).
- **`m = 2` for 64-bit `N`.** A continuous-model artifact; with the discrete rung
  `k = ⌈e(m)·D⌉`, `m = 3` is better at that size.
- **Multi-limb Coppersmith (`N^(3/16)`).** The bivariate form already gives exactly `N^(1/4)`.
- **"Batch Coppersmith" (Cohn–Heninger).** Unverified attribution.

## Open question

Can the LLL constant be driven low enough in Rust to move the crossover below 64-bit?
