# nary (Python)

The least-significant-digit ladder for factoring `n = a * b`, as a dependency-free Python
package. Same API and behaviour as the Rust crate in the repository root.

## Install

From this directory:

```sh
pip install .
```

Or use the package in place: run Python from `python/`, or add `python/` to `PYTHONPATH`.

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
| `ladder(n) -> Factor \| None` | Smallest factor pair of `n`, or `None` when `n` is prime |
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
| `ladder_cut(n, margin=0, m=None)` | Ladder to rung `ceil(d/2)` (`d` = digits of `isqrt(n)`), then Coppersmith per candidate |
| `coppersmith_lsb(n, p0, r, x_bound, m=None)` | Divisor `d` of `n` with `d == p0 (mod r)` and `(d - p0)/r < x_bound` |
| `lll(basis)` | Exact LLL reduction of an integer row basis (pure Python, `Fraction`) |

`m` is the lattice size: `2*m` polynomials of degree `2*m - 1`; `None` tries `m = 3` then 5.
The `x_bound` must sit below `N**(1/4)`; `ladder_cut` picks the rung so that it does.
The method needs `n` big enough for the lattice constants to fit, so tiny inputs (like 121)
return `None` from `ladder_cut` and are better served by `ladder`.

## Test

```sh
python -m unittest discover -s tests -t .
```

11 tests, including a brute-force cross-check of `ladder` against trial division for every
`n` from 4 to 5000.

## Limitations

- Exponential cost in the digit count of the smaller factor: about `4 * 10**(d - 1)` nodes
  for a factor of `d` digits. Use Pollard rho, the quadratic sieve or GNFS for real inputs.
- Python integers do not overflow, so any `n` is accepted, but the walk is only practical for
  small inputs.
