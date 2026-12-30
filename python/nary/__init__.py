"""The least-significant-digit ladder: a factor search that guesses the low digits of
``a`` and ``b`` from the unit digit up, one digit per rung.

On rung ``width`` a node holds the low ``width`` digits of each factor, a residue pair
``a * b == n (mod 10**width)``. Growing a node picks the next digit of ``a``; the next
digit of ``b`` is then forced, because ``a`` is a unit modulo ``10**width``. Every child
of every node survives the congruence, so the ladder eliminates nothing: rung ``width``
always holds ``4 * 10**(width - 1)`` nodes, the number of units modulo ``10**width``.
"""

from __future__ import annotations

from dataclasses import dataclass

from ._progress import bar

__all__ = [
    "Factor",
    "Rung",
    "child",
    "consistent",
    "grow",
    "isqrt",
    "ladder",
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
    flag does nothing.
    """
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
