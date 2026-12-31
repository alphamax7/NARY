# nary (Python)

The least-significant-digit ladder for factoring `n = a * b`, as a dependency-free Python
package. Same API and behaviour as the Rust crate in the repository root.

## Install

From this directory:

```sh
pip install .
```

Or use the package in place: run Python from `python/`, or add `python/` to `PYTHONPATH`.

## Rust backend

The heavy loops run in the Rust crate in the repository root, loaded as a cdylib with
`ctypes` (stdlib, no dependency).  Build it once:

```sh
python -m nary.build        # cargo build --release, copies the cdylib next to nary/
```

`nary._rust` then loads `nary/libnary.so` (`libnary.dylib` on macOS, `nary.dll` on
Windows) — or `$NARY_LIB` if set — and these functions call Rust:

| Python | Rust |
|---|---|
| `nary.ladder(n)` | `nary_ladder` (the `ladder` walk); with `progress=True`, `nary_ladder_progress` |
| `nary.ladder_stream(n)` | `nary_ladder_stream` |
| `nary.ladder_wheel(n, wheel)` | `nary_ladder_wheel` |
| `nary.lehman(n)` | `nary_lehman` |
| `nary.coppersmith.ladder_cut(n)` (default arguments) | `nary_ladder_cut`, or `nary_ladder_cut_progress` with `progress=True` |

Without the library every one of them falls back to the pure-Python code, and the answers
are identical either way (`tests/test_rust_backend.py` checks this when the library exists
and is skipped when it does not).  `ladder(..., progress=True)` also runs in Rust (the callback drives the tqdm bar); only the
non-default `ladder_cut(margin, m, smooth)` arguments stay in Python.

## Quick start

```python
import nary

f = nary.ladder(899)          # Factor(a=29, b=31, width=2, tested=16)
print(f.a, f.b, f.width, f.tested)
```

Command line:

```sh
python -m nary 899            # 29 * 31 (rung 2, 16 nodes tested)
python -m nary 97             # 97 is prime
python -m nary --progress 899  # same, with a tqdm bar per rung when tqdm is installed
python -m nary --rho 1385714527346956804281479401   # 33951954458761 * 40813984038241 (Pollard rho)
```

After `pip install .`, the same command is `nary 899`.

## API

| Item | What it does |
|---|---|
| `Rung(width, a, b)` | One candidate: the low `width` digits of each factor |
| `Factor(a, b, width, tested)` | A factor pair, the rung that found it, and the nodes examined |
| `rung_size(width) -> int` | `4 * 10**(width - 1)`: how many nodes the rung holds |
| `consistent(n, node) -> bool` | `a * b == n (mod 10**width)`; true for every grown node |
| `child(n, node, x) -> Rung` | The child whose next digit of `a` is `x`, with `b`'s digit forced |
| `grow(n, node) -> list[Rung]` | The ten children of a node, ascending in `a` |
| `ladder(n, progress=False) -> Factor \| None` | Smallest factor pair of `n`, or `None` when `n` is prime; `progress=True` shows a tqdm bar per rung |
| `isqrt(n) -> int` | Floor of the square root of `n` |

`Rung` and `Factor` are frozen dataclasses, so they compare by value and can be used in sets
and dicts.

`ladder` returns at rung 1 with `tested == 1` for even `n`, and for multiples of 5 that are
not multiples of 3 (5 is not a unit digit, so the ladder itself cannot find it). A multiple
of both 3 and 5, such as 45, goes through the ladder and returns the smaller factor 3.

## Build the ladder yourself

```python
n = 899
rung1 = [nary.Rung(width=1, a=d, b=(n % 10 * inv) % 10) for d, inv in ((1, 1), (3, 7), (7, 3), (9, 9))]
rung2 = [nary.child(n, node, x) for x in range(10) for node in rung1]
assert len(rung2) == 40
assert all(nary.consistent(n, node) for node in rung2)
```

## Ladder + Coppersmith

`nary.coppersmith` stops the ladder at half the digits and finishes with a lattice
(Coppersmith's least-significant-bit theorem: knowing `p mod r` with `r >= N**(1/4)` lets you
factor `N` in polynomial time).

```python
from nary.coppersmith import ladder_cut

f = ladder_cut(1009 * 1013)     # Factor(a=1009, b=1013, width=2, tested=4)
```

`ladder(1009*1013)` walks to rung 4 and tests 848 nodes; `ladder_cut` stops at rung 2 (4
candidates) and runs one LLL reduction per candidate.

| Item | What it does |
|---|---|
| `ladder_cut(n, margin=0, m=None, smooth=False, progress=False)` | Ladder to rung `ceil(d/2)` (`d` = digits of `isqrt(n)`), then Coppersmith per candidate; `smooth=True` uses a smooth modulus `r` instead of `10**k`; `progress=True` shows a tqdm bar over the candidates |
| `coppersmith_lsb(n, p0, r, x_bound, m=None)` | Divisor `d` of `n` with `d == p0 (mod r)` and `(d - p0)/r < x_bound` |
| `lll(basis)` | Exact LLL reduction of an integer row basis (pure Python, `Fraction`) |
| `choose_m(n, x_bound)` | Cheapest lattice size `m` whose root bound covers `x_bound` (cost-model sweep over the qualifying `m`) |
| `smooth_modulus(n, limit)` | Smooth `r` in `[n**0.25, 8 n**0.25]` with the lowest predicted cost |

`m` is the lattice size: `2*m` polynomials of degree `2*m - 1`. `None` picks it once for the
whole rung with `choose_m`: among the `m` with `theta(m) = (m-1)/(2(2m-1)) >= log(X)/log(n) + 0.02`
(0.167, 0.200, 0.214, 0.222 for `m = 2..5`, tending to 0.25) it takes the cheapest under
`T(m) = (c_LLL(m) + c_node)·4·10^(k(m)-1)`.  The winner is a step function of the digit
count (m = 2 at D = 11..27, then m = 3, 4, 5, 6 rotate with the ceiling `k(m) = ceil(e(m)·D)`),
which is why it sweeps instead of taking the smallest qualifying `m`. The `x_bound` must sit below
`N**(1/4)`; `ladder_cut` picks the rung so that it does. Tiny inputs (like 121) fall back to
the plain `ladder` walk, whose lattice constants do not fit below `isqrt(n) <= 10_000`.

### What it costs

The cut trades node count for lattice work, one LLL per candidate:

$$
T(m) = (c_{\text{LLL}}(m) + c_{\text{node}})\cdot 4\cdot 10^{k(m)-1},
\qquad k(m) = \lceil e(m)\cdot D\rceil,
\qquad e(m) = \frac{m}{4m-2},
\qquad D = \log_{10} n .
$$

Measured here (pure Python, `ladder_stream` and `coppersmith_lsb` with the integer LLL):
`c_node ≈ 0.14 µs` (136 ns per ladder node), `c_LLL(m=3) ≈ 0.8 ms`, so
`c_LLL/c_node ≈ 5.6·10^3`. The ladder costs `c_node·4·10^(D/2−1)` and the cut
`(c_LLL + c_node)·4·10^(0.3D−1)`, so the cut wins once `10^(0.2D) > 1 + c_LLL/c_node`:

| D = log10 n | cut / ladder |
|---|---|
| 19 (64-bit) | 1.8× slower |
| 20 | 0.57× (cut wins) |
| 23 | 0.18× (5× faster) |
| 26 | 0.06× (17× faster) |

So the crossover is around `D ≈ 20` (`n ≈ 10^20`): below it the ladder is cheaper, above it
the cut is. (The same calculation with the Rust constants — `c_node = 53 ns`,
`c_LLL(3) = 0.41 ms` — puts the crossover at the same place, D = 20.) Use the cut when the
walk would be astronomical, not as a speed default.

## Practical factoring: the wheel and Pollard rho

`nary.rho` is the path that actually gets used:

```python
from nary.rho import factor

factor(1009 * 1013)        # (1009, 1013)
factor(2**61 - 1)          # None  (prime, deterministic Miller-Rabin)
```

| Item | What it does |
|---|---|
| `factor(n, wheel_limit=1000)` | Smallest factor pair: wheel (primes below `wheel_limit`), then Pollard rho |
| `pollard_rho(n)` | Brent's variant, `O(n**(1/4))` expected |
| `is_prime(n)` | Deterministic Miller-Rabin for `n < 2**64` |
| `primes_below(limit)` | Sieve of Eratosthenes |

Pollard rho is `O(n**(1/4))` expected with cheap arithmetic and beats ladder + Coppersmith
at every size; the ladder's niche is a deterministic guarantee (`m = 2` gives a deterministic
`O(n**(1/3))` walk, the same class as Lehman's algorithm) and the proofs. A wheel to `10**6`
settles ~96% of random inputs before rho runs (`e**-gamma / ln 10**6 = 0.041`).

## Progress bar

`nary` has no hard dependency on tqdm. Pass `progress=True` to `ladder` or `ladder_cut`, or
`--progress` on the CLI, and the bar appears when tqdm is importable and stderr is a tty:

```python
nary.ladder(899, progress=True)                 # one bar per rung, total = len(rung)
nary.ladder_cut(1009 * 1013, progress=True)     # one bar over the candidates
```

`nary/_progress.py` loads tqdm lazily (`None` when missing), passes `total=` so the bar shows
a percentage, uses `leave=False` and `mininterval=0.2` (one bar per rung, not one redraw per
node), and stays off when `NO_PROGRESS` is set or stderr is not a tty. Without tqdm the
flag is a no-op and the iterable is returned unchanged.

With the Rust backend built the bar is driven by a Rust callback instead of a Python loop:
`nary_ladder_progress(n, out, cb, ctx)` and `nary_ladder_cut_progress(...)` call
`cb(ctx, width, tested, total)` after every node (or candidate), and `_rust.py` turns that
into one tqdm bar per rung via `_progress.open_bar`.

## Test

```sh
python -m unittest discover -s tests -t .
```

30 tests: the ladder (brute-force cross-check for every `n` from 4 to 5000), the Coppersmith
step, LLL, and the wheel / rho pipeline.

## Limitations

- Exponential cost in the digit count of the smaller factor: about `4 * 10**(d - 1)` nodes
  for a factor of `d` digits. Use Pollard rho, the quadratic sieve or GNFS for real inputs.
- Python integers do not overflow, so any `n` is accepted, but the walk is only practical for
  small inputs.
