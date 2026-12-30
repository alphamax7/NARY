"""Tests for the wheel, Miller-Rabin, Pollard rho and the factor() pipeline."""

from __future__ import annotations

import unittest

from nary.rho import factor, is_prime, pollard_rho, primes_below


class RhoTests(unittest.TestCase):
    def test_primes_below(self) -> None:
        self.assertEqual(primes_below(2), [])
        self.assertEqual(primes_below(12), [2, 3, 5, 7, 11])
        self.assertEqual(len(primes_below(1000)), 168)

    def test_is_prime(self) -> None:
        for p in (2, 3, 5, 7, 97, 1009, 7919, 2**31 - 1, 2**61 - 1):
            self.assertTrue(is_prime(p), p)
        for c in (0, 1, 4, 9, 91, 143, 1009 * 1013, 2**32 + 1):
            self.assertFalse(is_prime(c), c)

    def test_pollard_rho_finds_a_factor(self) -> None:
        for n in (1009 * 1013, 10007 * 10009, 99991 * 99989, 3 * 7919, 101 * 103):
            d = pollard_rho(n)
            self.assertIsNotNone(d)
            self.assertEqual(n % d, 0)
            self.assertTrue(1 < d < n)
        self.assertIsNone(pollard_rho(97))

    def test_factor_pipeline_matches_trial_division(self) -> None:
        for n in range(4, 3000):
            want = None
            for d in range(2, int(n**0.5) + 1):
                if n % d == 0:
                    want = (d, n // d)
                    break
            got = factor(n, wheel_limit=50)
            self.assertEqual(got, want, n)

    def test_factor_on_larger_semiprimes(self) -> None:
        self.assertEqual(factor(1009 * 1013), (1009, 1013))
        self.assertEqual(factor(99991 * 99989), (99989, 99991))
        self.assertIsNone(factor(2**61 - 1))


if __name__ == "__main__":
    unittest.main()
