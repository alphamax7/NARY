"""Ladder + Coppersmith: stop the digit ladder at half the digits and let a lattice finish.

Coppersmith's least-significant-bit theorem says that for an ``n``-bit ``N = p*q``,
knowing ``p mod r`` for any ``r >= 2**(n/4)`` lets you factor ``N`` in time polynomial
in ``log N``.  That is half the digits of the smaller factor, so the ladder only has to
reach rung ``k = ceil(d/2)`` (``d`` = digits of ``isqrt(n)``): about ``4 * 10**(k-1)``
candidates instead of ``4 * 10**(d-1)``, the square root of the work.

Each candidate ``p0 = a_k`` gives ``p = p0 + r*x`` with ``0 <= x < X`` and
``X <= N**(1/4)``.  With ``f(x) = x + p0 * r**-1 (mod N)`` the true ``x`` is a root of
``f`` modulo ``p``, so Howgrave-Graham's univariate method applies: build the lattice of
the polynomials ``N**(m-i) * f**i`` and ``x**i * f**m``, LLL-reduce, and take the gcd of
the two shortest vectors.
"""

from __future__ import annotations

import math
from fractions import Fraction
from math import comb

__all__ = ["choose_m", "coppersmith_lsb", "ladder_cut", "lll", "smooth_modulus"]


# --------------------------------------------------------------------------- LLL


def _dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def lll(basis, delta=Fraction(3, 4)):
    """LLL-reduce an integer row basis (classical algorithm, exact arithmetic).

    Returns the reduced rows as new integer lists.  The Gram-Schmidt data is updated
    incrementally: a size reduction touches one row of ``mu``, and a swap is O(n) — the
    textbook exchange formulas — instead of recomputing Gram-Schmidt for every row.
    """
    b = [list(map(int, row)) for row in basis]
    n = len(b)
    width = len(b[0])

    # B[i] = ||b*_i||^2, mu[i][j] = <b_i, b*_j> / B[j], mu[i][i] = 1.
    B = [Fraction(0)] * n
    mu = [[Fraction(0)] * n for _ in range(n)]
    bs = [[Fraction(0)] * width for _ in range(n)]

    def gram_schmidt(i):
        v = [Fraction(x) for x in b[i]]
        for j in range(i):
            den = _dot(bs[j], bs[j])
            if den == 0:
                raise ValueError("lll: basis rows must be linearly independent")
            mu[i][j] = _dot(b[i], bs[j]) / den
            v = [v[t] - mu[i][j] * bs[j][t] for t in range(width)]
        mu[i][i] = Fraction(1)
        bs[i] = v
        B[i] = _dot(v, v)
        if B[i] == 0:
            raise ValueError("lll: basis rows must be linearly independent")

    for i in range(n):
        gram_schmidt(i)

    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = round(mu[k][j])
                b[k] = [b[k][t] - q * b[j][t] for t in range(width)]
                for t in range(j + 1):
                    mu[k][t] -= q * mu[j][t]
        if B[k] >= (delta - mu[k][k - 1] ** 2) * B[k - 1]:
            k += 1
            continue
        # Exchange b[k-1] and b[k]: update mu and B in O(n).
        u = mu[k][k - 1]
        Bk, Bkm1 = B[k], B[k - 1]
        b[k], b[k - 1] = b[k - 1], b[k]
        for j in range(k - 1):
            mu[k][j], mu[k - 1][j] = mu[k - 1][j], mu[k][j]
        newB = Bk + u * u * Bkm1
        mu[k][k - 1] = u * Bkm1 / newB
        B[k - 1] = newB
        B[k] = Bk * Bkm1 / newB
        for i in range(k + 1, n):
            t = mu[i][k]
            mu[i][k] = mu[i][k - 1] - u * t
            mu[i][k - 1] = t + mu[k][k - 1] * mu[i][k]
        k = max(k - 1, 1)
    return b


# ------------------------------------------------------------------ polynomials


def _poly_trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def _poly_gcd(a, b):
    """Monic gcd of two polynomials over Q (coefficients low degree first)."""
    a = _poly_trim([Fraction(x) for x in a])
    b = _poly_trim([Fraction(x) for x in b])
    while not (len(b) == 1 and b[0] == 0):
        while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
            shift = len(a) - len(b)
            factor = a[-1] / b[-1]
            for i in range(len(b)):
                a[shift + i] -= factor * b[i]
            _poly_trim(a)
        a, b = b, a
    if a[-1] != 0:
        lead = a[-1]
        a = [c / lead for c in a]
    return a


# ------------------------------------------------------------------ Coppersmith


def choose_m(n, x_bound):
    """The smallest lattice size ``m`` whose Howgrave-Graham bound covers ``x_bound``.

    Theorem 4.4 gives roots up to ``N**theta(m)`` with ``theta(m) = (m-1)/(2*(2m-1))``
    (0.167, 0.200, 0.214, 0.222 for m = 2..5, tending to 0.25).  The lattice constant
    ``2**((2m-1)/4)`` eats a little slack, so the rule asks for
    ``theta(m) >= log(x_bound)/log(n) + 0.02``.
    """
    ratio = math.log(x_bound) / math.log(n)
    for m in range(2, 20):
        if (m - 1) / (2 * (2 * m - 1)) >= ratio + 0.02:
            return m
    return 20


_SMOOTH_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19)
#: c_LLL(m) in node-equivalents, calibrated so that c_LLL(3) = 5e4.
_LLL_UNIT = 5e4 / 243.0


def _smooth_between(lo, hi):
    """All numbers in ``[lo, hi]`` built from the primes 2..19."""
    out = []

    def rec(i, v):
        if i == len(_SMOOTH_PRIMES):
            if lo <= v <= hi:
                out.append(v)
            return
        while v <= hi:
            rec(i + 1, v)
            v *= _SMOOTH_PRIMES[i]

    rec(0, 1)
    return sorted(set(out))


def _phi_smooth(r):
    """Euler phi of a number built from the primes 2..19."""
    out = r
    for p in _SMOOTH_PRIMES:
        if r % p == 0:
            out = out // p * (p - 1)
    return out


def smooth_modulus(n, limit):
    """Pick a smooth modulus ``r`` in ``[n**0.25, 8 n**0.25]`` with the lowest predicted cost.

    The cut needs ``r >= n**0.25``; the candidates are the units mod ``r``, ``phi(r)`` of
    them.  A smooth ``r`` has ``phi(r)/r ~ 0.19`` against ``0.4`` for ``10**k``, at the
    price of a larger ``m`` when ``r`` sits close to the bound.  Returns ``(r, m)``.
    """
    lo = max(2, math.isqrt(math.isqrt(n)))
    best = None
    for r in _smooth_between(lo, 8 * lo):
        if math.gcd(r, n) != 1:
            continue  # r must be invertible mod n
        m = choose_m(n, limit // r + 1)
        if m > 8:
            continue
        cost = (_LLL_UNIT * m ** 5 + 1) * _phi_smooth(r)
        if best is None or cost < best[0]:
            best = (cost, r, m)
    if best is None:
        return None, None
    return best[1], best[2]

def coppersmith_lsb(n, p0, r, x_bound, m=None):
    """Find a divisor ``d`` of ``n`` with ``d == p0 (mod r)`` and ``0 <= (d - p0)/r < x_bound``.

    Returns ``d`` or ``None``. Needs ``gcd(r, n) == 1`` and ``x_bound`` inside the
    Coppersmith bound (about ``N**(1/4)`` for a balanced semiprime).  ``m`` sets the
    lattice size (2*m polynomials, degree ``2*m - 1``); ``None`` picks it with
    ``choose_m`` and falls back to ``2*m`` if that lattice misses the root.
    """
    if m is not None:
        return _coppersmith_lsb(n, p0, r, x_bound, m)
    m0 = choose_m(n, x_bound)
    for mm in (m0, 2 * m0):
        d = _coppersmith_lsb(n, p0, r, x_bound, mm)
        if d is not None:
            return d
    return None


def _coppersmith_lsb(n, p0, r, x_bound, m):
    if x_bound < 1:
        return None
    c = (p0 * pow(r, -1, n)) % n
    # f(x) = x + c has the root x0 modulo p, where p = p0 + r*x0 divides n.
    dim = 2 * m
    rows = []
    for i in range(m):
        row = [0] * dim
        ni = n ** (m - i)
        for k in range(i + 1):
            row[k] = ni * comb(i, k) * c ** (i - k) * x_bound ** k
        rows.append(row)
    for i in range(m):
        row = [0] * dim
        for k in range(m + 1):
            row[i + k] = comb(m, k) * c ** (m - k) * x_bound ** (i + k)
        rows.append(row)

    basis = lll(rows)
    polys = [[Fraction(row[k], x_bound ** k) for k in range(dim)] for row in basis[:2]]
    g = _poly_gcd(polys[0], polys[1])
    if len(g) != 2 or g[1] == 0:
        return None
    root = -g[0] / g[1]
    if root.denominator != 1:
        return None
    d = p0 + r * root.numerator
    if 1 < d < n and n % d == 0:
        return d
    return None


# ---------------------------------------------------------------------- ladder


def _rung1(n):
    from . import Rung

    inv10 = {1: 1, 3: 7, 7: 3, 9: 9}
    n1 = n % 10
    return [Rung(width=1, a=d, b=(n1 * inv10[d]) % 10) for d in (1, 3, 7, 9)]


def ladder_cut(n, margin=0, m=None, smooth=False, progress=False):
    """Factor ``n`` with Coppersmith, using the rung cut by default.

    ``smooth=True`` picks a smooth modulus ``r`` in place of ``10**k`` (fewer candidates,
    ``phi(r)``), and falls back to the rung path when the lattice misses.
    ``progress=True`` shows a tqdm bar over the candidates when tqdm is installed.
    """
    f = _ladder_cut(n, margin, m, smooth, progress)
    if f is None and smooth:
        f = _ladder_cut(n, margin, m, False, progress)
    return f


def _ladder_cut(n, margin=0, m=None, smooth=False, progress=False):
    """Factor ``n`` by walking the ladder to rung ``ceil(d/2) + margin`` and finishing with
    Coppersmith.

    ``d`` is the digit count of ``isqrt(n)``.  The walk builds ``4 * 10**(k-1)`` candidates
    at rung ``k`` and runs one lattice reduction per candidate, so the work is about
    ``10**(d/2)`` instead of ``10**d``.  Returns the factor pair, or ``None``.

    ``m`` is the lattice size; ``None`` picks it once for the whole rung with ``choose_m``.
    If every candidate misses, retry with a larger ``m`` (the lattice size is the one knob
    that trades root bound against cost).
    """
    from . import Factor, _next_rung, isqrt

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
    r, ms = smooth_modulus(n, limit) if smooth else (None, None)
    if r is not None:
        cands = [a for a in range(1, r) if math.gcd(a, r) == 1]
        width = 0
    else:
        digits = len(str(limit))
        k = (digits + 1) // 2 + margin
        rung = _rung1(n)
        width = 1
        while width < k:
            rung = _next_rung(n, rung)
            width += 1
        r = 10 ** k
        cands = [node.a for node in rung]

    x_bound = limit // r + 1
    if m is None:
        m = ms if ms is not None else choose_m(n, x_bound)
    # r must be invertible mod n for the lattice; when it is not (n divisible by 2 or 5
    # but not caught above, e.g. 15 = 3 * 5), only the plain division test can hit.
    invertible = math.gcd(r, n) == 1
    tested = 0
    if progress:
        from ._progress import bar

        cands = bar(cands, f"candidates mod {r} ({len(cands)})", len(cands))
    for a in cands:
        tested += 1
        if a > 1 and a <= limit and n % a == 0:
            return Factor(a=a, b=n // a, width=width, tested=tested)
        d = coppersmith_lsb(n, a, r, x_bound, m=m) if invertible else None
        if d is not None:
            lo, hi = (d, n // d) if d <= n // d else (n // d, d)
            return Factor(a=lo, b=hi, width=width, tested=tested)
    if limit <= 10_000:
        # The lattice constants do not fit tiny inputs; the plain walk is cheap there.
        from . import ladder

        return ladder(n)
    return None
