# TODO

Open work on `nary`, with the evidence behind each item. The cost model used below is

$$
T(m) \;=\; \bigl(c_{\text{LLL}}(m) + c_{\text{node}}\bigr)\cdot 4\cdot 10^{k(m)-1},
\qquad k(m) = \lceil e(m)\cdot D\rceil,
\qquad e(m) = \frac{m}{4m-2},
\qquad D = \log_{10} N .
$$

Measured in this repo: `c_node ≈ 1 µs` (Python) and 53 ns (Rust, `-O`); `c_LLL(m=3) ≈ 0.9 ms`
(Python, integer LLL) and 0.41 ms (Rust).  With the Python numbers `c_LLL / c_node ≈ 5·10^4`
before the incremental and integer LLL, ≈ 1.7·10^4 after.

Rust refit (`coppersmith_lsb`, `-O`, `m = 2..6`, three `n`): `c_LLL(3) / c_node ≈ 7.8·10^3`
and `c_LLL(m) ∝ m^4.75` (least squares over 15 points; per-`n` exponents 4.2 to 5.5) — the
Python fit is `m^4.2`.  `choose_m` in `src/lattice.rs` uses the Rust constants
(`C_LLL3_NODES = 7.8e3`, `C_LLL_EXP = 4.75`); the Python one keeps `5e4/243 · m^5`.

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
12. **Stream the candidate list in `ladder_cut`** — the rung path now generates
    `a in range(1, r)` with `a % 2 and a % 5` instead of materialising `4·10^(k-1)` `Rung`
    nodes (77 MB peak at `k = 6` → ~0.001 MB).
13. **Integer-only LLL** — Cohen's `d_i`/`λ` formulation, no `Fraction`: Coppersmith
    `m=3` 0.005 s → 0.0009 s, `m=5` 0.035 s → 0.0066 s.
14. **Benchmark `c_node` in Rust** — 53 ns per ladder node (`rustc -O`, 848-node walk
    repeated 20 000 times).
15. **Literature note** — README "Related work": Pollard–Strassen, Hittmeir, Harvey.
25. **CLI progress bar** — tqdm-style: `rung 9:  57%|████████▋      | 228,000,000/400,000,000 [00:04<00:03, 57.0M/s]` (unicode blocks, rate with k/M/G, mm:ss clocks), 30 cells, 0.2 s throttle, `\r` on a tty (a newline per rung), plain lines when redirected.
24. **Prime-sieve ladder** — `ladder_sieve(n)`: segmented sieve over `[5, isqrt(n)]`, one division per prime. Candidates: 167 vs 404 (wheel) at 1009, 50.8M vs 213M at 10⁹ (4.2×); wall time 2.24 s vs 0.56 s, so the marking cost (`X ln ln X`) outweighs the fewer divisions. `nary --method sieve`.
23. **Lehman probe stage** — `lehman` runs `k = 1..=probe_kmax(n)` before the trial division
    (PROBE_K 4096, PROBE_X 200 000): close pairs are found at once (`tested = 1` for
    1000000007·1000000009 vs ~500 000 trial divisions). Same in the Python fallback.
22. **Progress for `--method big`** — `ladder_big_with(&BigInt, on)`; the callback now reports
    the position inside the rung (`walk_progress`), so the percentages stay ≤ 100%.
21. **Big-integer ladder in Rust** — `lattice::ladder_big(&BigInt)`, `isqrt_big`, `BigInt::from_decimal/rem_u64/shl/to_u64/bits`; `nary --method big N`.
20. **Rust CLI binary** — `src/bin/nary.rs` (`cargo run --bin nary -- 889`): `--progress`,
    `--method ladder|stream|wheel|lehman|cut`, `--wheel W`, `-h`; output matches the Python CLI.
19. **Rust `ladder` streams (the patch's methodology)** — `ladder(n)` is now the 30030-wheel
    stream plus the closed-form `walk_cost`; `ladder_walk(n)` keeps the rung walk. Memory:
    130 MB → 11 MB for a 7-digit factor; 9-digit factor 0.07 s. Python's `ladder` fallback
    streams too (`ladder_stream`) when `progress=False`.
18. **Progress through the Rust backend** — `ladder_with` / `ladder_cut_with` call an
    `on(width, tested, total)` hook; `nary_ladder_progress` / `nary_ladder_cut_progress`
    expose it over the C ABI and `_rust.py` drives one tqdm bar per rung from the callback.
17. **Python backend is Rust** — `src/ffi.rs` (cdylib C ABI) + `python/nary/_rust.py` (ctypes):
    `ladder`, `ladder_stream`, `ladder_wheel`, `lehman`, `ladder_cut` run in Rust when
    `python -m nary.build` has been run; pure-Python fallbacks otherwise.
16. **Rust port of LLL and Coppersmith** — `src/lattice.rs`: `BigInt` (Knuth division),
    integer `lll`, `coppersmith_lsb`, `choose_m`, `ladder_cut`; results match the Python
    (`coppersmith_lsb(1009*1013, 9, 100, 11, 3) == Some(1009)`, `ladder_cut(1009*1013)`
    tested 4, `10007*10009` tested 3). `coppersmith_lsb` 0.66 ms in Rust vs 0.9 ms Python.

## Remaining

- **Pollard–Strassen** — the deterministic `N^(1/4+o(1))` method that is the better answer
  to "deterministic factoring" than ladder + Coppersmith.  Cost estimate for u64
  (`B = 2^32`, `M = 2^16`): the product tree for `∏_{i<M}(t−i)` is ~2.2·10^9 modmuls and
  the evaluation + gcds ~4.3·10^9, i.e. **13–32 s** schoolbook (2–5 ns per modmul), about
  **0.8 s** with Karatsuba (pre-reduce `(a+b) mod n` so products stay under 2^128) and
  ~8.9 MB.  It supersedes `ladder_sieve` (one gcd per 2^16 candidates instead of one
  division per prime).
- **Big-integer backend for the rest of the crate** — `lattice::BigInt` covers the ladder
  (`ladder_big`, `ladder_big_with`, `isqrt_big`); `lehman`, `ladder_cut` and the wheel are
  still `u64`-only.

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

## Open question (answered: no)

*Can the LLL constant be driven low enough in Rust to move the crossover below 64-bit?*

The crossover between `ladder_cut` and `lehman` solves
`(c_LLL + c_node)·4·10^{0.3D−1} = C_L·10^{D/3}` (the `10^{k−1}` of the cost model, with
`k = 0.3D` for `m = 3`), i.e.

$$
D^* = 30\left(\log_{10}\frac{4(c_{\text{LLL}} + c_{\text{node}})}{C_L} - 1\right).
$$

With `c_node = 53 ns` and `c_LLL(3) = 0.66 ms` (Rust) that is **D* = 154 / 142 / 124** digits
for a Lehman op cost `C_L` of 2 / 5 / 20 ns — and still 70 / 58 / 40 digits after a 660×
speedup (`c_LLL = 1 µs`).  What 64-bit (`D = 19.3`) would need is
`c_LLL = 11.0·C_L − 53` ns: **−31 / +2 / +167** ns for `C_L = 2 / 5 / 20` ns, against
660 000 ns today.  So no constant-factor LLL work closes the gap: the answer is **no**, and
the deterministic `u64` answer is `lehman` plus Pollard–Strassen.

## Choosing `m`: the winner is a step function

Sweeping the cost model over `m = 2..10` and `D = 10..90` (ceiling rungs
`k(m) = ⌈e(m)·D⌉`, `c_LLL ∝ m⁵`): `m = 2` wins at D = 11, 12, 14, 15, 17, 18, 21, 24, 27;
from D ≈ 28 the winner rotates through `m = 3, 4, 5, 6` (and reaches `m = 7` at
74, 78, 81, 85, 89 and `m = 9` at 83).  So `choose_m` sweeps the qualifying `m` and takes
the cheapest rather than the smallest.  The exact list depends on the `c_LLL ∝ m⁵`
assumption: with `m⁴` the winner reaches `m = 10`, with `m⁶` only `m = 7` and `m = 2` wins
24 times — the oscillation itself is robust, the individual digits are not.
