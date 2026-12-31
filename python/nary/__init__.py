"""The least-significant-digit ladder: a factor search that guesses the low digits of
``a`` and ``b`` from the unit digit up, one digit per rung.

On rung ``width`` a node holds the low ``width`` digits of each factor, a residue pair
``a * b == n (mod 10**width)``. Growing a node picks the next digit of ``a``; the next
digit of ``b`` is then forced, because ``a`` is a unit modulo ``10**width``. Every child
of every node survives the congruence, so the ladder eliminates nothing: rung ``width``
always holds ``4 * 10**(width - 1)`` nodes, the number of units modulo ``10**width``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from . import _rust
from ._progress import bar

__all__ = [
    "Factor",
    "Rung",
    "child",
    "consistent",
    "grow",
    "isqrt",
    "ladder",
    "ladder_stream",
    "ladder_wheel",
    "lehman",
    "rung_size",
]

#: The digits a factor coprime to 10 can end in.
UNIT_DIGITS = (1, 3, 7, 9)


@dataclass(frozen=True)
class Rung:
    """A live candidate on the digit ladder: the low ``width`` digits of each factor.

    ``a`` and ``b`` are residues modulo ``10**width`` and satisfy
    ``a * b == n (mod 10**width)``.
    """

    width: int
    a: int
    b: int


@dataclass(frozen=True)
class Factor:
    """A factor pair found by the ladder, and the work spent finding it."""

    a: int  #: the smaller factor
    b: int  #: the larger factor
    width: int  #: the rung it was found on: the number of digits of ``a``
    tested: int  #: how many rung nodes the walk examined, including rejected ones


def _inv10(d: int) -> int:
    """The inverse of a unit digit modulo 10."""
    if d == 1:
        return 1
    if d == 3:
        return 7
    if d == 7:
        return 3
    if d == 9:
        return 9
    raise ValueError(f"{d!r} is not a unit digit")


def isqrt(n: int) -> int:
    """The floor of the square root of ``n``."""
    if n < 0:
        raise ValueError("isqrt() argument must be nonnegative")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def rung_size(width: int) -> int:
    """How many nodes rung ``width`` holds: ``4 * 10**(width - 1)``, the count of units
    modulo ``10**width``. The ladder never drops a node on the congruence, so this is the
    whole rung."""
    if width < 0:
        raise ValueError("width must be nonnegative")
    if width == 0:
        return 0
    return 4 * 10 ** (width - 1)


def consistent(n: int, node: Rung) -> bool:
    """True while the node is still consistent with ``n``: ``a * b == n (mod 10**width)``.

    Every node the ladder grows satisfies this, so this test eliminates nothing.
    """
    m = 10 ** node.width
    return (node.a * node.b) % m == n % m


def _prep(n: int, node: Rung) -> tuple[int, int, int, int]:
    """The data every child of ``node`` shares: ``(10**width, t, a**-1 mod 10, b mod 10)``.

    ``t = (n - a*b) / 10**width (mod 10)`` costs one product of two ``width``-digit
    numbers and does not depend on the child digit, so it is computed once per node and
    reused for all ten children.
    """
    p = 10 ** node.width
    m = p * 10
    t = ((n % m + m - (node.a * node.b) % m) % m) // p
    return p, t, _inv10(node.a % 10), node.b % 10


def _child_from(node: Rung, prep: tuple[int, int, int, int], x: int) -> Rung:
    p, t, inv, b0 = prep
    y = (((t + 10 - (x * b0) % 10) % 10) * inv) % 10
    return Rung(width=node.width + 1, a=node.a + x * p, b=node.b + y * p)


def child(n: int, node: Rung, x: int) -> Rung:
    """The child of ``node`` whose next digit of ``a`` is ``x``.

    ``a`` grows to ``a + x * 10**width``, and the next digit ``y`` of ``b`` is the unique
    digit with ``a * b == n (mod 10**(width + 1))``: ``y = (t - x * b) * a**-1 (mod 10)``,
    where ``t = (n - a * b) / 10**width (mod 10)``.
    """
    if not 0 <= x <= 9:
        raise ValueError("x must be a decimal digit")
    return _child_from(node, _prep(n, node), x)


def grow(n: int, node: Rung) -> list[Rung]:
    """The ten children of ``node`` on the next rung, ascending in ``a``."""
    prep = _prep(n, node)
    return [_child_from(node, prep, x) for x in range(10)]


def _next_rung(n: int, rung: list[Rung]) -> list[Rung]:
    """The children of every node of ``rung``, ascending in ``a`` (digit outer, node inner).

    ``t`` is computed once per node instead of once per child: ten times fewer products.
    """
    prepared = [(node, _prep(n, node)) for node in rung]
    out: list[Rung] = []
    for x in range(10):
        for node, prep in prepared:
            out.append(_child_from(node, prep, x))
    return out


def _rung1(n: int) -> list[Rung]:
    """The four rung-1 nodes of ``n``."""
    n1 = n % 10
    return [Rung(width=1, a=d, b=(n1 * _inv10(d)) % 10) for d in UNIT_DIGITS]


def ladder(n: int, progress: bool = False) -> Factor | None:
    """Factor ``n`` by walking the digit ladder: start from the four unit digits and grow
    one digit at a time until a node divides ``n``.

    Returns the smallest factor pair, or ``None`` when ``n`` is prime. Even ``n`` and
    multiples of 5 return at rung 1 with ``tested == 1``, because those factors are not
    coprime to 10.

    The walk visits every unit modulo ``10**width``, so it examines about
    ``4 * 10**(d - 1)`` nodes for a factor of ``d`` digits.

    ``progress=True`` shows a tqdm bar per rung when tqdm is installed; without tqdm the
    flag does nothing.  With the Rust backend built (``python -m nary.build``) the walk
    runs in Rust; the pure-Python code is the fallback.
    """
    if _rust.available() and 0 <= n < (1 << 64):
        return _rust.ladder(n, progress=progress)
    if not progress:
        # Pure-Python fallback: the same walk, streamed (O(1) memory, same `tested`).
        return ladder_stream(n)
    if n < 4:
        return None
    if n % 2 == 0:
        return Factor(a=2, b=n // 2, width=1, tested=1)
    if n % 5 == 0 and n % 3 != 0:
        q = n // 5
        if q < 2:
            return None
        return Factor(a=5, b=q, width=1, tested=1)
    limit = isqrt(n)
    rung = _rung1(n)
    width = 1
    tested = 0
    while True:
        nodes = bar(rung, f"rung {width} ({len(rung)} nodes)", len(rung)) if progress else rung
        for node in nodes:
            tested += 1
            if node.a > 1 and node.a <= limit and n % node.a == 0:
                return Factor(a=node.a, b=n // node.a, width=width, tested=tested)
        if 10 ** width > limit:
            return None
        rung = _next_rung(n, rung)
        width += 1


def ladder_stream(n: int) -> Factor | None:
    """The same walk as :func:`ladder` with O(1) memory: rung ``k`` is the ascending list
    of units modulo ``10**k``, so the candidates are enumerated in place.

    Runs in Rust when the backend is built; the pure-Python fallback is below.
    """
    if _rust.available() and 0 <= n < (1 << 64):
        return _rust.ladder_stream(n)
    if n < 4:
        return None
    if n % 2 == 0:
        return Factor(a=2, b=n // 2, width=1, tested=1)
    if n % 5 == 0 and n % 3 != 0:
        q = n // 5
        return Factor(a=5, b=q, width=1, tested=1) if q >= 2 else None
    limit = isqrt(n)
    tested = 0
    width = 1
    p10 = 10
    while True:
        for a in range(1, p10):
            if a % 2 != 0 and a % 5 != 0:
                tested += 1
                if a > 1 and a <= limit and n % a == 0:
                    return Factor(a=a, b=n // a, width=width, tested=tested)
        if p10 > limit:
            return None
        p10 *= 10
        width += 1


def ladder_wheel(n: int, wheel: int = 30030) -> Factor | None:
    """Like :func:`ladder_stream`, but only numbers coprime to ``wheel`` are tested.

    ``wheel`` must be a multiple of 30 (30, 210, 30030); anything else falls back to
    :func:`ladder_stream`.  The wheel's own primes are trial-divided first.
    """
    if _rust.available() and 0 <= n < (1 << 64):
        return _rust.ladder_wheel(n, wheel)
    if wheel < 30 or wheel % 30 != 0:
        return ladder_stream(n)
    if n < 4:
        return None
    if n % 2 == 0:
        return Factor(a=2, b=n // 2, width=1, tested=1)
    if n % 5 == 0 and n % 3 != 0:
        q = n // 5
        return Factor(a=5, b=q, width=1, tested=1) if q >= 2 else None
    w = wheel
    while w % 2 == 0:
        w //= 2
    p = 3
    while p * p <= w:
        if w % p == 0:
            if n % p == 0:
                return None if p == n else Factor(a=p, b=n // p, width=1, tested=1)
            while w % p == 0:
                w //= p
        p += 2
    if w > 1 and n % w == 0:
        return None if w == n else Factor(a=w, b=n // w, width=1, tested=1)
    limit = isqrt(n)
    residues = [u for u in range(1, wheel) if math.gcd(u, wheel) == 1]
    tested = 0
    width = 1
    p10 = 10
    while True:
        block = 0
        while block < p10:
            for r in residues:
                a = block + r
                if a >= p10:
                    continue
                tested += 1
                if a > 1 and a <= limit and n % a == 0:
                    return Factor(a=a, b=n // a, width=width, tested=tested)
            block += wheel
        if p10 > limit:
            return None
        p10 *= 10
        width += 1


_SIEVE_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73)
_QR = {p: {(y * y) % p for y in range(p)} for p in _SIEVE_PRIMES}


#: Probe budget: at most this many multipliers and about this many candidates.
_PROBE_K = 4096
_PROBE_X = 200_000


def _probe_kmax(n: int, ceil_c: int) -> int:
    """How many multipliers the Lehman probe tries: at most ``_PROBE_K`` and about
    ``_PROBE_X`` candidates (each window is ``n**(1/6)/(4*sqrt(k))``), at least 1."""
    k_lim = min(ceil_c, _PROBE_K)
    n6 = n ** (1 / 6)
    used, k = 0, 0
    while k < k_lim:
        used += int(n6 / (4 * math.sqrt(k + 1))) + 3
        if used > _PROBE_X and k >= 1:
            break
        k += 1
    return k


def _icbrt(n: int) -> int:
    """Floor of the cube root of ``n``."""
    c = round(n ** (1 / 3))
    while (c + 1) ** 3 <= n:
        c += 1
    while c > 0 and c ** 3 > n:
        c -= 1
    return c


def lehman(n: int) -> Factor | None:
    """Deterministic ``O(n^(1/3))`` factoring (Lehman) with a 20-prime quadratic-residue
    sieve on ``a^2 - 4kn``; ``width`` is 0 (not a ladder rung).

    Runs in Rust when the backend is built; the pure-Python fallback is below.
    """
    if _rust.available() and 0 <= n < (1 << 64):
        return _rust.lehman(n)
    if n < 4:
        return None
    if n % 2 == 0:
        return Factor(a=2, b=n // 2, width=0, tested=1)
    c = _icbrt(n)
    ceil_c = c if c ** 3 == n else c + 1
    n6 = n ** (1 / 6)
    tested = 0

    def window(k: int, tested: int) -> tuple[int, int]:
        """Lehman for one k: (divisor, tested) — the divisor is 0 when nothing is found."""
        kn4 = 4 * k * n
        s = isqrt(kn4)
        a0 = s if s * s == kn4 else s + 1
        span = int(n6 / (4 * math.sqrt(k))) + 1
        for a in range(a0, a0 + span + 1):
            d = a * a - kn4
            if any(d % p not in _QR[p] for p in _SIEVE_PRIMES):
                continue
            tested += 1
            b = isqrt(d)
            if b * b == d:
                g = math.gcd(a + b, n)
                if 1 < g < n:
                    return g, tested
        return 0, tested

    # 1. probe: small k first — cheap, sound for any n, finds close pairs at once
    pre = _probe_kmax(n, ceil_c)
    for k in range(1, pre + 1):
        g, tested = window(k, tested)
        if g:
            lo, hi = (g, n // g) if g <= n // g else (n // g, g)
            return Factor(a=lo, b=hi, width=0, tested=tested)

    # 2. trial division to cbrt(n)
    for p in range(3, c + 1, 2):
        tested += 1
        if n % p == 0:
            return Factor(a=p, b=n // p, width=0, tested=tested)

    # 3. the rest of the Lehman window
    for k in range(pre + 1, ceil_c + 1):
        g, tested = window(k, tested)
        if g:
            lo, hi = (g, n // g) if g <= n // g else (n // g, g)
            return Factor(a=lo, b=hi, width=0, tested=tested)
    return None
