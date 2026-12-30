# factor

The least-significant-digit ladder for factoring `n = a * b` in pure Blood: `caps: []`, no FFI, no `unsafe`.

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
| `ladder(n) -> Option<Factor> fails { std.Overflow }` | Smallest factor pair of `n`, or `.None` when `n` is prime |

`ladder` leaves the ladder at rung 1 for even `n` and for multiples of 5, since those factors
are not coprime to 10. It fails `std.Overflow` for `n >= 10^18`, where the rung arithmetic
leaves `u64`.

## Example

```blood
let f = factor.ladder(899u64)?          // .Some(Factor { a: 29, b: 31, width: 2, tested: 16 })
let r = factor.rung_size(3u32)          // 400
let kid = factor.child(899u64, factor.Rung { width: 1u32, a: 7u64, b: 3u64 }, 1u64)
```

## Limitations

- The cost is exponential in the digit count of the smaller factor: it is a demonstration of
  the digit ladder, not a fast factoring algorithm. Use Pollard rho, the quadratic sieve or
  GNFS for real inputs.
- `n` must be below `10^18`; wider inputs need `pkg/uint`'s `U128`/`U256` for the rung
  arithmetic.
