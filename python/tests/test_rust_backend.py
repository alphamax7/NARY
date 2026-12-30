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

    def test_backend_agrees_across_its_own_methods(self) -> None:
        r = _rust
        for n in range(4, 400):
            base = r.ladder(n)
            for other in (r.ladder_stream(n), r.lehman(n), r.ladder_wheel(n, 30), r.ladder_wheel(n, 30030)):
                if base is None:
                    self.assertIsNone(other, n)
                else:
                    self.assertEqual((other.a, other.b), (base.a, base.b), n)
        self.assertEqual(r.ladder_wheel(15, 10), r.ladder_stream(15))


if __name__ == "__main__":
    unittest.main()
