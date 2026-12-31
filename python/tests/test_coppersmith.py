"""Tests for the LLL reduction, the Coppersmith small-root step, and ladder_cut."""

from __future__ import annotations

import math
import random
import unittest
from fractions import Fraction

from nary import Factor, ladder
from nary.coppersmith import _phi_smooth, coppersmith_lsb, ladder_cut, lll, smooth_modulus


def _reduced(basis, delta=Fraction(3, 4)):
    """True when the basis satisfies the LLL size and Lovász conditions."""
    n = len(basis)
    bs = []
    mu = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        v = [Fraction(x) for x in basis[i]]
        for j in range(i):
            num = sum(Fraction(basis[i][t]) * bs[j][t] for t in range(len(v)))
            den = sum(x * x for x in bs[j])
            mu[i][j] = num / den
            v = [v[t] - mu[i][j] * bs[j][t] for t in range(len(v))]
        bs.append(v)
    for i in range(n):
        for j in range(i):
            if abs(mu[i][j]) > Fraction(1, 2):
                return False
    for k in range(1, n):
        if sum(x * x for x in bs[k]) < (delta - mu[k][k - 1] ** 2) * sum(x * x for x in bs[k - 1]):
            return False
    return True


class LllTests(unittest.TestCase):
    def test_reduces_a_small_basis(self) -> None:
        basis = [[1, 1, 1], [1, 0, 2], [0, 1, 1]]
        self.assertTrue(_reduced(lll(basis)))
        self.assertEqual(lll(basis)[0], [-1, 0, 0])

    def test_finds_a_short_vector(self) -> None:
        basis = [[10, 0, 0], [0, 10, 0], [7, 3, 1]]
        reduced = lll(basis)
        self.assertTrue(_reduced(reduced))
        self.assertEqual(sum(x * x for x in reduced[0]), 11)

    def test_lll_on_random_bases(self) -> None:
        rng = random.Random(0)
        for _ in range(20):
            n = rng.choice([3, 4, 5])
            basis = [[rng.randint(-500, 500) for _ in range(n)] for _ in range(n)]
            self.assertTrue(_reduced(lll(basis)))

    def test_dependent_basis_is_refused(self) -> None:
        with self.assertRaises(ValueError):
            lll([[10, 0, 0], [0, 10, 0], [7, 3, 0]])


class CoppersmithTests(unittest.TestCase):
    def test_finds_the_factor_from_half_its_digits(self) -> None:
        n = 1009 * 1013
        # p = 1009 = 9 + 100*10, so p0 = 9, r = 100, x = 10 < 11.
        self.assertEqual(coppersmith_lsb(n, 9, 100, 11, m=3), 1009)

    def test_wrong_residue_returns_none(self) -> None:
        n = 1009 * 1013
        self.assertIsNone(coppersmith_lsb(n, 11, 100, 11, m=3))

    def test_ladder_cut_factors_a_semiprime(self) -> None:
        n = 1009 * 1013
        f = ladder_cut(n, m=3)
        self.assertEqual((f.a, f.b), (1009, 1013))
        self.assertEqual(f.a * f.b, n)

    def test_ladder_cut_uses_the_square_root_of_the_work(self) -> None:
        n = 1009 * 1013
        full = ladder(n)
        cut = ladder_cut(n, m=3)
        self.assertEqual((full.a, full.b), (cut.a, cut.b))
        # The full ladder walks to rung 4 (1009 has 4 digits); the cut stops at rung 2.
        self.assertEqual(full.width, 4)
        self.assertEqual(cut.width, 2)
        self.assertLess(cut.tested * 10, full.tested)

    def test_small_inputs_agree_with_ladder(self) -> None:
        for n in (91, 143, 49, 10007 * 10009):
            cut = ladder_cut(n, m=3)
            ref = ladder(n)
            self.assertEqual((cut.a, cut.b), (ref.a, ref.b), n)

    def test_choose_m_sweeps_the_cost_model(self) -> None:
        from nary.coppersmith import choose_m

        # 10^9 + 7 with x_bound 7: theta(2) already qualifies, but k(2) = ceil(D/3) = 4
        # against k(3) = ceil(0.3 D) = 3, so the ceiling makes m = 3 cheaper.
        self.assertEqual(choose_m(10**9 + 7, 7), 3)
        self.assertEqual(choose_m(1009 * 1013, 11), 3)
        # whenever some m qualifies, the sweep returns one that satisfies the bound
        # (theta -> 0.25 as m grows, so ratio + 0.02 must stay below 0.25)
        for n, x in ((10**12 + 7, 10**2), (10**18 + 7, 10**4), (10**24 + 7, 10**5)):
            m = choose_m(n, x)
            self.assertGreaterEqual((m - 1) / (2 * (2 * m - 1)), math.log(x) / math.log(n) + 0.02)
        # no m qualifies at all: the documented fallback is 20
        self.assertEqual(choose_m(10**24 + 7, 10**6), 20)

    def test_progress_flag_keeps_the_answer(self) -> None:
        self.assertEqual(ladder_cut(1009 * 1013, m=3, progress=True).a, 1009)
        self.assertEqual(ladder_cut(143, progress=True).a, 11)

    def test_prime_returns_none(self) -> None:
        self.assertIsNone(ladder_cut(101, m=3))

    def test_smooth_modulus_cut(self) -> None:
        self.assertEqual(ladder_cut(1009 * 1013, smooth=True).a, 1009)
        self.assertEqual(ladder_cut(143, smooth=True).a, 11)

    def test_smooth_modulus_needs_coprime_r(self) -> None:
        # n shares a factor with every smooth modulus, so the rung path must take over.
        for n in (21, 75, 45, 99, 3 * 1013):
            f = ladder_cut(n, smooth=True)
            self.assertIsNotNone(f, n)
            self.assertEqual(f.a * f.b, n)
            self.assertEqual(f.a, ladder(n).a)

    def test_smooth_modulus_beats_the_rung(self) -> None:
        n = 10**24 + 7
        limit = math.isqrt(n)
        r, m = smooth_modulus(n, limit)
        k = (len(str(limit)) + 1) // 2
        self.assertLess(_phi_smooth(r), 4 * 10 ** (k - 1))


if __name__ == "__main__":
    unittest.main()
