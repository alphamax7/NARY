"""ctypes binding to the Rust backend (the ``nary`` cdylib), when it is built.

The library is looked up in this order: ``$NARY_LIB``, then ``libnary.so``
(``libnary.dylib`` on macOS, ``nary.dll`` on Windows) next to this file.  Build it with
``python -m nary.build`` (which runs ``cargo build --release`` and copies the cdylib here).

When no library is found ``available()`` is False and the package keeps using the
pure-Python code.
"""

from __future__ import annotations

import ctypes
import os
from pathlib import Path

__all__ = [
    "available",
    "choose_m",
    "ladder",
    "ladder_cut",
    "ladder_stream",
    "ladder_wheel",
    "lehman",
]

_LIB_NAMES = ("libnary.so", "libnary.dylib", "nary.dll")

#: Progress callback: (ctx, width, tested_in_rung, rung_size).
_PROGRESS_CB = ctypes.CFUNCTYPE(
    None, ctypes.c_void_p, ctypes.c_uint64, ctypes.c_uint64, ctypes.c_uint64
)


def _find_library() -> str | None:
    env = os.environ.get("NARY_LIB")
    if env:
        return env
    here = Path(__file__).resolve().parent
    for name in _LIB_NAMES:
        path = here / name
        if path.exists():
            return str(path)
    return None


class _Backend:
    """Thin wrapper over the cdylib: every call returns a ``Factor`` or ``None``."""

    def __init__(self, cdll) -> None:
        self._cdll = cdll
        u64 = ctypes.c_uint64
        out = ctypes.POINTER(u64)
        for name in ("nary_ladder", "nary_ladder_stream", "nary_lehman", "nary_ladder_cut"):
            fn = getattr(cdll, name)
            fn.argtypes = [u64, out]
            fn.restype = ctypes.c_int
        fn = cdll.nary_ladder_wheel
        fn.argtypes = [u64, u64, out]
        fn.restype = ctypes.c_int
        for name in ("nary_ladder_progress", "nary_ladder_cut_progress"):
            fn = getattr(cdll, name)
            fn.argtypes = [u64, out, _PROGRESS_CB, ctypes.c_void_p]
            fn.restype = ctypes.c_int
        cdll.nary_choose_m.argtypes = [u64, u64]
        cdll.nary_choose_m.restype = u64

    def _call(self, fn, n: int, wheel: int | None = None):
        buf = (ctypes.c_uint64 * 4)()
        if wheel is None:
            found = fn(ctypes.c_uint64(n), buf)
        else:
            found = fn(ctypes.c_uint64(n), ctypes.c_uint64(wheel), buf)
        if not found:
            return None
        from . import Factor

        return Factor(a=int(buf[0]), b=int(buf[1]), width=int(buf[2]), tested=int(buf[3]))

    def _call_progress(self, fn, n: int, prefix: str):
        """Call a ``_progress`` variant, driving one tqdm bar per rung from the callback."""
        from ._progress import open_bar

        bars: dict[int, object] = {}
        last: dict[int, int] = {}

        def cb(_ctx, width, tested, total):
            bar = bars.get(width)
            if bar is None:
                bar = open_bar(f"{prefix} {width} ({total} nodes)", total)
                bars[width] = bar
                last[width] = 0
            delta = tested - last[width]
            if bar is not None and delta > 0:
                bar.update(delta)
            last[width] = tested

        buf = (ctypes.c_uint64 * 4)()
        c_cb = _PROGRESS_CB(cb)
        try:
            found = fn(ctypes.c_uint64(n), buf, c_cb, None)
        finally:
            for bar in bars.values():
                if bar is not None:
                    bar.close()
        if not found:
            return None
        from . import Factor

        return Factor(a=int(buf[0]), b=int(buf[1]), width=int(buf[2]), tested=int(buf[3]))

    def ladder(self, n: int, progress: bool = False):
        if progress:
            return self._call_progress(self._cdll.nary_ladder_progress, n, "rung")
        return self._call(self._cdll.nary_ladder, n)

    def ladder_stream(self, n: int):
        return self._call(self._cdll.nary_ladder_stream, n)

    def ladder_wheel(self, n: int, wheel: int):
        return self._call(self._cdll.nary_ladder_wheel, n, wheel)

    def lehman(self, n: int):
        return self._call(self._cdll.nary_lehman, n)

    def ladder_cut(self, n: int, progress: bool = False):
        if progress:
            return self._call_progress(self._cdll.nary_ladder_cut_progress, n, "candidates")
        return self._call(self._cdll.nary_ladder_cut, n)

    def choose_m(self, n: int, x_bound: int) -> int:
        return int(self._cdll.nary_choose_m(ctypes.c_uint64(n), ctypes.c_uint64(x_bound)))


_BACKEND: _Backend | None = None
_LOADED = False


def _load() -> _Backend | None:
    """Load the cdylib once; ``None`` when it is not built."""
    global _BACKEND, _LOADED
    if not _LOADED:
        _LOADED = True
        path = _find_library()
        if path is not None:
            try:
                _BACKEND = _Backend(ctypes.CDLL(path))
            except OSError:
                _BACKEND = None
    return _BACKEND


def available() -> bool:
    """True when the Rust cdylib is loaded."""
    return _load() is not None


def _fits(n: int) -> bool:
    return 0 <= n < (1 << 64)


def ladder(n: int, progress: bool = False):
    """Rust ``ladder(n)``, or ``None`` when the backend is missing or ``n`` is too big."""
    b = _load()
    if b is None or not _fits(n):
        return None
    return b.ladder(n, progress=progress)


def ladder_stream(n: int):
    b = _load()
    if b is None or not _fits(n):
        return None
    return b.ladder_stream(n)


def ladder_wheel(n: int, wheel: int):
    b = _load()
    if b is None or not _fits(n) or not _fits(wheel):
        return None
    return b.ladder_wheel(n, wheel)


def lehman(n: int):
    b = _load()
    if b is None or not _fits(n):
        return None
    return b.lehman(n)


def ladder_cut(n: int, progress: bool = False):
    b = _load()
    if b is None or not _fits(n):
        return None
    return b.ladder_cut(n, progress=progress)


def choose_m(n: int, x_bound: int):
    b = _load()
    if b is None or not _fits(n) or not _fits(x_bound):
        return None
    return b.choose_m(n, x_bound)
