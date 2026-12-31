"""Tests for the digit ladder, mirroring the Rust crate's unit tests plus a brute-force
cross-check against trial division."""

from __future__ import annotations

import unittest

from nary import Factor, Rung, child, consistent, grow, isqrt, ladder, rung_size


class LadderTests(unittest.TestCase):
    def test_finds_the_smallest_factor_pair(self) -> None:
        self.assertEqual(ladder(91), Factor(a=7, b=13, width=1, tested=3))
        self.assertEqual(ladder(143), Factor(a=11, b=13, width=2, tested=9))
        self.assertEqual(ladder(899), Factor(a=29, b=31, width=2, tested=16))

    def test_asymmetric_digit_widths_and_squares(self) -> None:
        self.assertEqual(ladder(7091), Factor(a=7, b=1013, width=1, tested=3))
        self.assertEqual(ladder(11099), Factor(a=11, b=1009, width=2, tested=9))
        self.assertEqual((ladder(121).a, ladder(121).b), (11, 11))
        self.assertEqual((ladder(49).a, ladder(49).b), (7, 7))

    def test_even_and_multiples_of_five_leave_at_rung_1(self) -> None:
        self.assertEqual(ladder(6), Factor(a=2, b=3, width=1, tested=1))
        self.assertEqual((ladder(15).a, ladder(15).b), (3, 5))
        self.assertEqual((ladder(1000).a, ladder(1000).b), (2, 500))

    def test_primes_return_none(self) -> None:
        for n in (2, 3, 97, 101, 7919):
            self.assertIsNone(ladder(n))

    def test_matches_trial_division_up_to_5000(self) -> None:
        for n in range(4, 5001):
            want = None
            for d in range(2, isqrt(n) + 1):
                if n % d == 0:
                    want = (d, n // d)
                    break
            got = ladder(n)
            if want is None:
                self.assertIsNone(got, n)
            else:
                self.assertEqual((got.a, got.b), want, n)
                self.assertEqual(got.a * got.b, n)

    def test_the_partner_digit_is_forced(self) -> None:
        n = 899
        n1 = n % 10
        rung1 = [Rung(width=1, a=d, b=(n1 * {1: 1, 3: 7, 7: 3, 9: 9}[d]) % 10) for d in (1, 3, 7, 9)]
        nxt = [child(n, node, x) for x in range(10) for node in rung1]
        self.assertEqual(len(nxt), 40)
        for node in nxt:
            self.assertTrue(consistent(n, node))
            hits = 0
            for y in range(10):
                b = (node.b // 10) * 10 + y
                if (node.a * b) % 100 == n % 100:
                    hits += 1
            self.assertEqual(hits, 1)

    def test_nothing_is_eliminated_so_a_rung_holds_every_unit(self) -> None:
        self.assertEqual(rung_size(0), 0)
        self.assertEqual(rung_size(1), 4)
        self.assertEqual(rung_size(2), 40)
        self.assertEqual(rung_size(3), 400)
        n = 899
        kids = grow(n, Rung(width=1, a=1, b=9))
        self.assertEqual(len(kids), 10)
        self.assertEqual([k.a for k in kids], list(range(1, 100, 10)))
        for kid in kids:
            self.assertTrue(consistent(n, kid))

    def test_the_walk_costs_ten_times_more_per_digit(self) -> None:
        self.assertEqual(ladder(91).tested, 3)
        self.assertEqual(ladder(143).tested, 9)
        self.assertEqual(ladder(899).tested, 16)
        self.assertLessEqual(ladder(143).tested, 4 + rung_size(2))
        self.assertLessEqual(ladder(899).tested, 4 + rung_size(2))

    def test_integer_square_root(self) -> None:
        self.assertEqual(isqrt(0), 0)
        self.assertEqual(isqrt(1), 1)
        self.assertEqual(isqrt(99), 9)
        self.assertEqual(isqrt(100), 10)
        self.assertEqual(isqrt(101), 10)
        self.assertEqual(isqrt(2**64 - 1), 4_294_967_295)
        with self.assertRaises(ValueError):
            isqrt(-1)

    def test_arbitrary_size_inputs(self) -> None:
        # Python integers do not overflow: the ladder works past u64 when the small
        # factor sits on a low rung.
        self.assertEqual(ladder(7 * 1_000_000_007).a, 7)
        node = Rung(width=9, a=999_999_999, b=290_448_385)
        self.assertTrue(consistent(2**64 - 1, node))

    def test_progress_is_a_passthrough_without_tqdm(self) -> None:
        from nary._progress import bar

        self.assertEqual(list(bar([1, 2, 3], "x", 3)), [1, 2, 3])
        self.assertEqual(list(bar([1, 2, 3], "x", 3, on=False)), [1, 2, 3])
        self.assertEqual(ladder(899, progress=True), ladder(899))
        self.assertEqual(ladder(143, progress=True), ladder(143))

    def test_cli_rho_and_usage(self) -> None:
        import io
        from contextlib import redirect_stderr, redirect_stdout

        from nary.__main__ import main

        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            self.assertEqual(main(["--rho", "1385714527346956804281479401"]), 0)
        self.assertEqual(out.getvalue().strip(), "33951954458761 * 40813984038241")

        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            self.assertEqual(main(["--rho", "97"]), 0)
        self.assertEqual(out.getvalue().strip(), "97 is prime")

        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            self.assertEqual(main([]), 2)
        self.assertIn("usage: nary", err.getvalue())

    def test_bad_arguments(self) -> None:
        with self.assertRaises(ValueError):
            child(899, Rung(width=1, a=7, b=7), 10)
        with self.assertRaises(ValueError):
            rung_size(-1)


if __name__ == "__main__":
    unittest.main()
