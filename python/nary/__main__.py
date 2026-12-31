"""``python -m nary N``: factor one number with the digit ladder.

``--rho`` uses Pollard rho instead (for numbers the ladder cannot reach), and a number
above ``u64`` warns that the ladder will take about ``isqrt(n)`` trial divisions.
"""

from __future__ import annotations

import sys

from . import isqrt, ladder


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    progress = "--progress" in args
    if progress:
        args.remove("--progress")
    use_rho = "--rho" in args
    if use_rho:
        args.remove("--rho")
    if len(args) != 1:
        print("usage: nary [--progress] [--rho] N", file=sys.stderr)
        return 2
    try:
        n = int(args[0])
    except ValueError:
        print(f"not an integer: {args[0]}", file=sys.stderr)
        return 2
    if n < 0:
        print("N must be nonnegative", file=sys.stderr)
        return 2
    if n < 4:
        print(f"{n} has no factor pair (n < 4)")
        return 0
    if use_rho:
        from .rho import factor

        pair = factor(n)
        if pair is None:
            print(f"{n} is prime")
            return 0
        print(f"{pair[0]} * {pair[1]}")
        return 0
    if n >= 1 << 64:
        print(
            f"warning: {n} is above u64; the ladder needs about isqrt(n) = {isqrt(n):,} "
            "trial divisions. Use --rho.",
            file=sys.stderr,
        )
    found = ladder(n, progress=progress)
    if found is None:
        print(f"{n} is prime")
        return 0
    print(f"{found.a} * {found.b} (rung {found.width}, {found.tested} nodes tested)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
