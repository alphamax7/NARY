"""The Rust backend (``python/nary/libnary.so``): when it is built, its answers must be
the pure-Python ones.  Skipped when the library has not been built."""

import unittest

from nary import Factor, _rust, ladder, ladder_stream, ladder_wheel, lehman
from nary.coppersmith import ladder_cut


@unittest.skipUnless(_rust.available(), "Rust backend not built (run python -m nary.build)")
class RustBackendTests(unittest.TestCase):
    def test_known_values(self) -> None:
        self.assertEqual(ladder(889), Factor(a=7, b=127, width=1, tested=3))
        self.assertEqual(ladder(899), Factor(a=29, b=31, width=2, tested=16))
        self.assertEqual(ladder(143), Factor(a=11, b=13, width=2, tested=9))
        self.assertEqual(ladder_cut(1009 * 1013), Factor(a=1009, b=1013, width=2, tested=4))
        self.assertEqual(ladder_cut(143), Factor(a=11, b=13, width=1, tested=1))
        self.assertIsNone(ladder(97))
        self.assertIsNone(ladder_cut(101))

    def test_progress_goes_through_the_rust_callback(self) -> None:
        self.assertEqual(ladder(899, progress=True), ladder(899))
        self.assertEqual(ladder_cut(1009 * 1013, progress=True), ladder_cut(1009 * 1013))
        # the callback is driven by Rust: one call per wheel unit tried for 899
        # (1, 17, 19, 23, 29), reporting the rung position the walk would report
        import ctypes

        from nary import _rust

        lib = _rust._load()
        calls = []
        buf = (ctypes.c_uint64 * 4)()
        cb = _rust._PROGRESS_CB(lambda ctx, w, t, tot: calls.append((w, t, tot)))
        found = lib._cdll.nary_ladder_progress(ctypes.c_uint64(899), buf, cb, None)
        self.assertEqual(found, 1)
        self.assertEqual(list(buf), [29, 31, 2, 16])
        self.assertEqual(len(calls), 5)
        self.assertEqual(calls[0], (1, 1, 4))
        self.assertEqual(calls[-1], (2, 12, 40))

    def test_backend_agrees_across_its_own_methods(self) -> None:
        r = _rust
        for n in range(4, 400):
            base = r.ladder(n)
            # the ladder methods return the smallest pair; lehman returns *a* pair (its
            # probe may find a larger divisor first), so compare it by product only
            for other in (r.ladder_stream(n), r.ladder_wheel(n, 30), r.ladder_wheel(n, 30030)):
                if base is None:
                    self.assertIsNone(other, n)
                else:
                    self.assertEqual((other.a, other.b), (base.a, base.b), n)
            got = r.lehman(n)
            if base is None:
                self.assertIsNone(got, n)
            else:
                self.assertEqual(got.a * got.b, n, n)
                self.assertTrue(1 < got.a <= got.b, n)
        self.assertEqual(r.ladder_wheel(15, 10), r.ladder_stream(15))


if __name__ == "__main__":
    unittest.main()
