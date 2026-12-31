# nary — usage

`nary` is a small, dependency-free Rust crate: the least-significant-digit ladder for
factoring `n = a * b`.

## Requirements

- Rust 1.58 or newer, edition 2021.
- No external crates, no build script, no features.

## Build and test

```sh
cargo build
cargo test
```

There is no binary target; use the library from a program or from `cargo test`.

## Command line

`nary` is a binary (also `cargo run --bin nary -- 889`):

```sh
cargo run --bin nary -- 889            # 7 * 127 (rung 1, 3 nodes tested)
cargo run --bin nary -- 899            # 29 * 31 (rung 2, 16 nodes tested)
cargo run --bin nary -- 97             # 97 is prime
cargo run --bin nary -- --progress 899 # a progress bar on stderr
cargo run --bin nary -- --method lehman 899     # 29 * 31 (5 nodes tested)
cargo run --bin nary -- --method cut 1022117    # the cut ladder + Coppersmith
cargo run --bin nary -- --method wheel --wheel 30 899
```

Options: `-p/--progress`, `-m/--method ladder|stream|sieve|wheel|lehman|cut|big`,
`--wheel W` (default 30030), `-h/--help`.  Exit code 2 on a usage error.

`--progress` draws a tqdm-style bar on stderr — redrawn in place on a terminal, one line
per update when redirected — throttled to 0.2 s:

```text
rung 9:  57%|████████████████▋      | 228,000,000/400,000,000 [00:04<00:03, 57.0M/s]
```

Unicode blocks `█▏▎▍▌▋▊▉`, `done/total` with thousands separators, `[elapsed<eta, rate/s]`
with tqdm's `k`/`M`/`G` suffixes and `mm:ss` (or `h:mm:ss`) clocks.

It resets on each rung (`walk_progress` gives the position inside the rung) and works with
`--method ladder` and `--method big`.

`N` must fit in `u64` (up to 18446744073709551615, 20 digits) for the ladder methods; a
larger number gets `too large for u64: ... use --method big for the BigInt ladder`.
`--method big` runs `lattice::ladder_big` on a `BigInt`:

```sh
cargo run --bin nary -- --method big 100900000000000000039351
# 1009 * 100000000000000000039 (rung 4, 848 nodes tested)
```

It is the same walk (units mod 30030, after 3, 7, 11, 13), so it needs about `isqrt(n)`
divisions — the CLI prints that number first.  `--progress` works with it too
(`ladder_big_with` takes the same `on(width, position_in_rung, rung_size)` hook):

```sh
cargo run --bin nary -- --method big --progress 100000000700000000039000000273
# rung 9: 399613004 of 400000000 nodes ( 99.9%)  8.5s
# 1000000007 * 100000000000000000039 (rung 10, 844444447 nodes tested)
```  For a fast factor of a big `N` use
`python -m nary --rho N`.  Output is the same line the
Python CLI prints: `a * b (rung w, t nodes tested)`.

Without cargo:

```sh
rustc --edition 2021 --crate-type lib src/lib.rs -o libnary.rlib
rustc --edition 2021 --extern nary=libnary.rlib src/bin/nary.rs -o nary
./nary 889
```

## Try it on one number

`examples/factor.rs` takes `n` on the command line (default 889):

```sh
cargo run --example factor -- 889
# 889 = 7 * 127 (rung 1, 3 nodes tested)
cargo run --example factor -- 899
# 899 = 29 * 31 (rung 2, 16 nodes tested)
```

It tries `ladder`, then `lehman`, and prints `n is prime` when neither finds a factor.

Without cargo:

```sh
rustc --edition 2021 --crate-type lib src/lib.rs -o libnary.rlib
rustc --edition 2021 --extern nary=libnary.rlib examples/factor.rs -o factor
./factor 889
```

## Quick start

```rust
fn main() {
    match nary::ladder(899) {
        Some(f) => println!("{} * {} (rung {}, {} nodes tested)", f.a, f.b, f.width, f.tested),
        None => println!("prime"),
    }
}
```

`ladder(899)` prints `29 * 31 (rung 2, 16 nodes tested)`.

## API

### `ladder(n: u64) -> Option<Factor>`

Walks the rungs from the unit digits and returns the smallest factor pair of `n`, or `None`
when `n` is prime. Even `n` and multiples of 5 return at rung 1 with `tested == 1`, because
those factors are not coprime to 10. Any `u64` input is safe: products inside a rung use
`u128`.

Cost: about `4 * 10^(d - 1)` nodes for a factor of `d` digits, so `ladder` is practical only
for inputs up to roughly 12 digits.

### `ladder_walk(n: u64) -> Option<Factor>`

The digit ladder walked for real: it keeps a whole rung of `4 * 10^(d - 1)` `Rung` values
alive (about 130 MB for a 7-digit factor). Kept for teaching and cross-checking.

`ladder(n)` returns the same `Factor` — same `a`, `b`, `width`, `tested` — by streaming the
candidates through the 30030 wheel and computing `width` and `tested` in closed form
(`walk_cost(a) = (digits(a), 4*(10^(w-1)-1)/9 + 4*(a/10) + pos)`), so its memory is flat
(~11 MB peak, measured on a 9-digit factor) and a 9-digit factor takes ~0.07 s.

### What it costs: `ladder` vs `ladder_cut`

Measured (Rust `-O`): `c_node = 53 ns` per ladder node, `c_LLL(3) = 0.41 ms` per lattice.
The ladder costs `c_node·4·10^(D/2−1)` and the cut `(c_LLL + c_node)·4·10^(0.3D−1)` with
`D = log10 n`, so the cut wins once `10^(0.2D) > 1 + c_LLL/c_node`, i.e. from **D ≈ 20**
(`n ≈ 10^20`): at 64-bit it is 2.4× slower, at D = 23 it is 4× faster, at D = 26 12× faster.
Below that, `ladder` (streaming) or `lehman` is the cheaper deterministic choice.

### `lattice::ladder_big(&BigInt) -> Option<BigFactor>`

The digit ladder on arbitrary-precision integers, for `n` above `u64`.  It streams the same
30030 wheel with `n mod a` and reports `BigFactor { a, b, width, tested }`; `width` and
`tested` come from the same closed form.  It returns `None` when `n` is prime, and also
when the smaller factor is above `u64::MAX` (the search could not reach it anyway).

```rust
let n = nary::lattice::BigInt::from_decimal("100900000000000000039351").unwrap();
let f = nary::lattice::ladder_big(&n).unwrap();
assert_eq!(f.a.to_text(), "1009");
```

### `ladder_sieve(n: u64) -> Option<Factor>`

The ladder's answer is always prime, so the candidates can be the primes instead of the
units: a segmented sieve of Eratosthenes over `[5, isqrt(n)]` (blocks of 65536, O(block)
memory), then one division per prime.  Candidate counts against the 30030 wheel:

| factor bound | wheel `tested` | sieve `tested` | ratio |
|---|---|---|---|
| 1009 | 404 | 167 | 2.4× |
| 10⁹ | 213 120 196 | 50 847 532 | 4.2× |

Wall time on the 10⁹ case (Rust `-O`): wheel 0.56 s, sieve 2.24 s — the sieve tests 4.2×
fewer numbers but marks ~2.5·10⁹ composite slots (`X·ln ln X`) to find them, so the wheel
still wins in time.  `tested` here counts the primes tried, not `walk_cost`.

### `ladder_stream(n: u64) -> Option<Factor>`

The same walk with O(1) memory: rung `k` is the ascending list of units modulo `10^k`, so it
can be enumerated in place. Same answer and the same `tested` count as `ladder`.

### `ladder_wheel(n: u64, wheel: u64) -> Option<Factor>`

Same walk, but only numbers coprime to `wheel` are tested (the wheel's own primes are
trial-divided first). `wheel` must be a multiple of 30 — 30, 210 or 30030 give densities
0.267, 0.229 and 0.192 against 0.400 for the plain ladder; anything else falls back to
`ladder_stream`.

### `lattice::lll`, `lattice::coppersmith_lsb`, `lattice::ladder_cut`

The lattice half of the crate, ported from `python/nary/coppersmith.py`:

- `lattice::BigInt` — a small signed arbitrary-precision integer (add, sub, mul, Knuth
  division, gcd, pow); the crate stays zero-dependency.
- `lattice::lll(&[Vec<BigInt>]) -> Vec<Vec<BigInt>>` — integer LLL (Cohen's `d_i`/`lam`),
  exact, O(n) swap update.
- `lattice::coppersmith_lsb(n, p0, r, x_bound, m) -> Option<u64>` — the Howgrave-Graham
  lattice of `proof/04`, reduced, root read from the gcd of the two shortest rows.
- `lattice::ladder_cut(n) -> Option<Factor>` — streams the units mod `10^k` at rung
  `ceil(d/2)`, one lattice per candidate; falls back to `ladder` for `isqrt(n) <= 10 000`.

```rust
let f = nary::lattice::ladder_cut(1009 * 1013).unwrap();
assert_eq!((f.a, f.b, f.width, f.tested), (1009, 1013, 2, 4));
assert_eq!(nary::lattice::coppersmith_lsb(1009 * 1013, 9, 100, 11, 3), Some(1009));
```

### `lehman(n: u64) -> Option<Factor>`

Deterministic `O(n^(1/3) log n)` factoring in three stages:

1. **probe** — Lehman's `a^2 - 4kn = b^2` search for `k = 1..=probe_kmax(n)` only (at most
   `PROBE_K = 4096` multipliers and about `PROBE_X = 200_000` candidates).  It is sound for
   any `n` (a hit is checked with `gcd`), and it finds close factor pairs (`p ≈ q`) at
   once: `lehman(1000000007 * 1000000009)` reports `tested = 1` instead of the 500 000
   trial divisions the old order spent first.
2. **trial division** to `floor(cbrt(n))`.
3. **Lehman** for the remaining `k` up to `ceil(cbrt(n))`, complete once the trial division
   has left `n` with no factor `<= cbrt(n)`.

A 20-prime quadratic-residue sieve on `a^2 - 4kn` filters the candidates.  `width` is 0
(not a rung); `tested` counts the trial-division steps plus the candidates that survived
the sieve.  `lehman` returns *a* factor pair (`a <= b`), not necessarily the smallest —
the probe may hit a larger divisor first; `ladder` is the one that guarantees the
smallest pair.

### `Factor`

```rust
pub struct Factor {
    pub a: u64,      // smaller factor
    pub b: u64,      // larger factor
    pub width: u32,  // rung it was found on = digits of a
    pub tested: u64, // rung nodes examined, including rejected ones
}
```

### `Rung`

```rust
pub struct Rung {
    pub width: u32, // low digits held
    pub a: u64,     // low digits of the first factor
    pub b: u64,     // low digits of the second factor, forced by a
}
```

`a` and `b` are residues modulo `10^width` with `a * b == n (mod 10^width)`.

### Building the ladder yourself

| Function | Returns |
|---|---|
| `rung_size(width)` | `4 * 10^(width - 1)`: how many nodes the rung holds |
| `consistent(n, node)` | `a * b == n (mod 10^width)`; true for every grown node |
| `child(n, node, x)` | the child whose next digit of `a` is `x`, with `b`'s digit forced |
| `grow(n, node)` | the ten children of a node, ascending in `a` |

```rust
let n = 899;
let rung1 = [
    nary::Rung { width: 1, a: 1, b: 9 },
    nary::Rung { width: 1, a: 3, b: 3 },
    nary::Rung { width: 1, a: 7, b: 7 },
    nary::Rung { width: 1, a: 9, b: 1 },
];
let rung2: Vec<nary::Rung> = (0..10)
    .flat_map(|x| rung1.iter().map(move |node| nary::child(n, *node, x)))
    .collect();
assert_eq!(rung2.len(), 40);
assert!(rung2.iter().all(|node| nary::consistent(n, *node)));
```

The four rung-1 nodes are the four unit digits with `b = n * a^-1 (mod 10)`; `ladder` builds
them for you.

## What to expect

- Rung `k` holds `4 * 10^(k - 1)` nodes and every one of them passes the congruence test, so
  the ladder eliminates nothing: the work is trial division over the same candidates.
- The forced-digit rule is the useful part: given the next digit of `a`, the next digit of `b`
  is unique, so `child` never branches over `b`.
- `ladder(91)` → `7 * 13` at rung 1 after 3 nodes; `ladder(143)` → `11 * 13` at rung 2 after 9;
  `ladder(899)` → `29 * 31` at rung 2 after 16; `ladder(7091)` → `7 * 1013` at rung 1 after 3.

## Limitations

- Exponential cost in the digit count of the smaller factor: use Pollard rho, the quadratic
  sieve or GNFS for real inputs.
- `u64` inputs only; wider numbers need a big-integer type for the rung arithmetic.

## Troubleshooting

- `ladder` returns `None` for 0, 1, 2 and 3 (`n < 4`), and for every prime.
- A `None` from a composite means `n` was not factored because the walk stopped when
  `10^width > isqrt(n)`; that cannot happen for a composite, so treat `None` as prime.
