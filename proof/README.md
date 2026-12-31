# Proofs

Every mathematical claim the code relies on, written out with the argument.

| File | What it proves |
|---|---|
| [01-ladder.md](01-ladder.md) | The rung congruence, the forced digit of `b`, why nothing is eliminated, completeness, termination, the `4·10^(k−1)` node count, the streaming enumeration, the closed-form `walk_cost`, the prime sieve (`ladder_sieve`) and `walk_progress` |
| [02-isqrt.md](02-isqrt.md) | The integer Newton square root returns `floor(sqrt(n))` (u64, u128 and `BigInt`), and `icbrt` is an exact floor cube root |
| [03-lll.md](03-lll.md) | The LLL invariants, termination, and the short-vector bound `‖b₁‖ ≤ 2^((n−1)/4) det(L)^(1/n)` |
| [04-howgrave-graham.md](04-howgrave-graham.md) | The small-root lemma, the lattice built in `coppersmith_lsb`, its determinant, and the bound `X < N^((m−1)/(2(2m−1)))` |
| [05-coppersmith-lsb.md](05-coppersmith-lsb.md) | The LSB theorem: `p mod r` with `r ≥ N^(1/4)` factors `N`; why rung `ceil(d/2)` is enough and why it costs `Θ(N^(1/4))` |
| [06-lehman.md](06-lehman.md) | Lehman's `a² − 4kn = b²` window `n^(1/6)/(4√k)`, the lossless per-`a` quadratic-residue sieve (and why skipping `k` is wrong), the wheel density `φ(W)/W`, why trial division to `cbrt(n)` is part of the theorem, and the probe (a partial `k` range is sound) |

## Notation

- `n` (also written `N`): the number to factor, odd and not divisible by 5.
- `10^k`: the modulus of rung `k`.
- `U_k = (Z/10^k)^×`, the units modulo `10^k`.
- `d`: the number of decimal digits of `floor(sqrt(n))`.
- `a*`: the smallest divisor of `n` greater than 1 (the smallest prime factor).
- `X`: a root bound, `|x₀| ≤ X`.
- `det(L)`: the determinant of the lattice `L` (the volume of its fundamental domain).

## What is assumed, not proved

- LLL runs in time polynomial in the dimension and the bit size of the entries (Lenstra–Lenstra–Lovász 1982).
- The Coppersmith step is a *bound*: the lattice gives a root when the norm condition of
  [04](04-howgrave-graham.md) holds, and the code retries with a larger lattice when it does not.
  Nothing here claims the bound is attained for every `n`.
