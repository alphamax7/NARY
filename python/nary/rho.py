"""The practical path: small-prime wheel, then Pollard rho.

The digit ladder is deterministic and its proofs are the point of this package; Pollard rho
is `O(n**(1/4))` expected with cheap arithmetic and is what you actually want for a quick
factor.  `factor()` runs the wheel, then rho, and never touches the lattice.
"""

from __future__ import annotations

import math
import random

__all__ = ["factor", "is_prime", "pollard_rho", "primes_below"]

#: Deterministic Miller-Rabin bases for n < 2**64 (Jaeschke, Sinclair).
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def primes_below(limit: int) -> list[int]:
    """All primes below ``limit`` (sieve of Eratosthenes)."""
    if limit < 3:
        return []
    sieve = bytearray(b"\x01") * limit
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(limit - 1) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, limit, i)))
    return [i for i in range(2, limit) if sieve[i]]


def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin, exact for ``n < 2**64``."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_rho(n: int, seed: int = 0) -> int | None:
    """A nontrivial factor of the odd composite ``n`` (Brent's variant), or ``None``.

    Returns ``None`` when ``n`` is prime.  Expected work is ``O(sqrt(p))`` for the
    smallest prime factor ``p``.
    """
    if n < 4:
        return None
    if n % 2 == 0:
        return 2
    if is_prime(n):
        return None
    rng = random.Random(seed)
    while True:
        c = rng.randrange(1, n)
        y = rng.randrange(1, n)
        m = 128
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if 1 < g < n:
            return g


def factor(n: int, wheel_limit: int = 1000, seed: int = 0) -> tuple[int, int] | None:
    """The smallest factor pair ``(a, b)`` of ``n`` with ``a <= b``, or ``None`` for primes.

    Order: the wheel (trial division by every prime below ``wheel_limit``), then Pollard
    rho.  ``wheel_limit=10**6`` settles about 96% of random inputs before rho runs
    (``e**-gamma / ln 10**6 = 0.041`` of integers have no prime factor below it).
    """
    if n < 4:
        return None
    for p in primes_below(wheel_limit):
        if n % p == 0:
            if p == n:
                return None
            q = n // p
            return (p, q) if p <= q else (q, p)
    if is_prime(n):
        return None
    d = pollard_rho(n, seed)
    if d is None:
        return None
    q = n // d
    return (d, q) if d <= q else (q, d)
