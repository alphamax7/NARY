# nary

The least-significant-digit ladder for factoring `n = a * b`, in Rust. No dependencies.

See [USAGE.md](USAGE.md) for build steps, the full API walkthrough and troubleshooting.
A Python package with the same API lives in [python/](python/README.md), including a
`ladder_cut` variant that stops at half the digits and finishes with Coppersmith's method,
and a `nary.rho` module (wheel + Pollard rho) for practical factoring.
See [TODO.md](TODO.md) for the open work and the measured cost model.
Open [visualizer/index.html](visualizer/index.html) in a browser to draw the ladder for any `n`.
The mathematics behind the code is proved in [proof/](proof/README.md).

## The method

Guess the low digits of both factors from the unit digit up. On rung `width` a node is a pair
of residues `(a, b)` modulo `10^width` with `a * b == n (mod 10^width)`. Growing a node picks the
next digit of `a`; the next digit of `b` is then forced, because `a` is a unit modulo `10^width`.

Every child of every node satisfies the congruence, so the ladder eliminates nothing: rung
`width` always holds `4 * 10^(width - 1)` nodes, exactly the units modulo `10^width`. A walk
that reaches a factor of `d` digits therefore tests about `4 * 10^(d - 1)` nodes, which is
trial division over the same candidates in digit order.

## API

| Item | What it does |
|---|---|
| `Rung { width, a, b }` | One candidate: the low `width` digits of each factor |
| `Factor { a, b, width, tested }` | A factor pair, the rung that found it, and the nodes examined |
| `rung_size(width) -> u64` | `4 * 10^(width - 1)`: how many nodes the rung holds |
| `consistent(n, node) -> bool` | `a * b == n (mod 10^width)`; true for every grown node |
| `child(n, node, x) -> Rung` | The child whose next digit of `a` is `x`, with `b`'s digit forced |
| `grow(n, node) -> Vec<Rung>` | The ten children of a node, ascending in `a` |
| `ladder(n) -> Option<Factor>` | Smallest factor pair of `n`, or `None` when `n` is prime — streams the 30030 wheel (O(1) memory) and computes `width`/`tested` in closed form (`walk_cost`) |
| `ladder_walk(n) -> Option<Factor>` | The same answer by really building the rungs: the teaching reference, O(4·10^(d−1)) memory |
| `ladder_stream(n) -> Option<Factor>` | The same walk with O(1) memory: rung `k` is the ascending list of units mod `10^k` |
| `ladder_wheel(n, wheel) -> Option<Factor>` | Same, testing only numbers coprime to `wheel` (10, 30, 210, 30030) |
| `ladder_sieve(n) -> Option<Factor>` | Candidates are the **primes** (segmented sieve): 1/ln X density vs 0.19 for the wheel; `tested` counts primes tried |
| `lehman(n) -> Option<Factor>` | Deterministic `O(n^(1/3))` factoring: Lehman probe (close pairs at once), trial division, Lehman window, 20-prime sieve; `width` is 0; returns a factor pair, not necessarily the smallest |
| `probe_kmax(n) -> u64` | How many multipliers the Lehman probe tries (≤ 4096, ~200 000 candidates) |
| `lattice::lll(&[Vec<BigInt>]) -> Vec<Vec<BigInt>>` | Integer LLL (Cohen's `d_i`/`lam` formulation), zero-dependency `BigInt` |
| `lattice::coppersmith_lsb(n, p0, r, x_bound, m) -> Option<u64>` | LSB Coppersmith: a divisor `d == p0 (mod r)` with `(d - p0)/r < x_bound` |
| `lattice::ladder_cut(n) -> Option<Factor>` | Rung `ceil(d/2)` streamed, one lattice per candidate, `ladder` fallback for `isqrt(n) <= 10 000` |
| `lattice::choose_m(n, x_bound) -> usize` | Cheapest lattice size `m` whose root bound covers `x_bound` (cost-model sweep; Rust constants `C_LLL3_NODES = 7.8e3`, `C_LLL_EXP = 4.75`) |
| `lattice::ladder_big(&BigInt) -> Option<BigFactor>` | The same ladder on `BigInt` (numbers above `u64`): 30030 wheel on `n mod a`, `BigFactor { a, b, width, tested }` |
| `lattice::ladder_big_with(&BigInt, on)` | Same, with the `on(width, position_in_rung, rung_size)` progress callback |
| `walk_cost(a) -> (u32, u64)` | `(width, tested)` the walk reports when it first divides `n` at `a` (closed form, proof/01 Corollary 1.13) |
| `walk_progress(a) -> (u32, u64, u64)` | `(width, position in its rung, rung size)` for the walk node at `a` |
| `lattice::isqrt_big(&BigInt) -> BigInt`, `BigInt::from_decimal(&str)` | Integer square root (Newton) and decimal parsing for the big ladder |
| `ffi::nary_*` (cdylib) | C ABI for the Python package: `python -m nary.build` then `nary.ladder(n)` runs in Rust |

`ladder`, `ladder_walk`, `ladder_stream` and `ladder_wheel` leave the ladder at rung 1 for even `n` and for multiples of 5, since those factors
are not coprime to 10. Products inside a rung use `u128`, so any `u64` input is safe from
overflow.

## Example

```rust
let f = nary::ladder(899).unwrap();
assert_eq!((f.a, f.b, f.width, f.tested), (29, 31, 2, 16));

let r = nary::rung_size(3);                  // 400
let kid = nary::child(899, nary::Rung { width: 1, a: 7, b: 3 }, 1);
```

## Command line

```sh
cargo run --bin nary -- 889          # 7 * 127 (rung 1, 3 nodes tested)
cargo run --bin nary -- --progress 899
cargo run --bin nary -- --method lehman 899
```

`--method ladder|stream|sieve|wheel|lehman|cut|big`, `--wheel W` (default 30030), `-h`.
`--progress` draws a tqdm-style bar: `rung 9:  57%|████████▋    | 228,000,000/400,000,000 [00:04<00:03, 57.0M/s]`.

## Test

```sh
cargo test
```

## Limitations

- The cost is exponential in the digit count of the smaller factor: it is a demonstration of
  the digit ladder, not a fast factoring algorithm. Use Pollard rho, the quadratic sieve or
  GNFS for real inputs.
- The fast paths take `u64`; `lattice::BigInt` + `ladder_big` (and `--method big`) handle larger `N`, but the ladder is `O(isqrt(n))`, so only small factors come out.

## Related work

The deterministic factoring exponents moved past the ladder's `O(n^(1/3))` long ago:
Pollard–Strassen `n^(1/4+o(1))`, Hittmeir `n^(2/9+o(1))`, Harvey `O(n^(1/5) log^(16/5) n)`.
For practical use: Pollard rho, SQUFOF, ECM, the quadratic sieve.
