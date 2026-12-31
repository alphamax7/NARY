"""Optional tqdm progress bars: tqdm when it is installed, a passthrough when it is not.

The bar goes on the rung loop (total known: ``len(rung)``) and on the cut's candidate
loop.  ``nary`` keeps no dependency: without tqdm the iterable is returned unchanged.
Set ``NO_PROGRESS=1`` to silence bars even when tqdm is present.
"""

from __future__ import annotations

import os
import sys

__all__ = ["bar", "enabled", "open_bar"]

_tqdm = None
_loaded = False


def _load():
    """Import tqdm once, lazily; ``None`` when it is not installed."""
    global _tqdm, _loaded
    if not _loaded:
        _loaded = True
        try:
            from tqdm import tqdm as _t

            _tqdm = _t
        except ImportError:
            _tqdm = None
    return _tqdm


def enabled() -> bool:
    """True when a bar would actually draw: tqdm installed, stderr a tty, NO_PROGRESS unset."""
    return _load() is not None and sys.stderr.isatty() and not os.environ.get("NO_PROGRESS")


def bar(iterable, desc: str, total: int | None = None, on: bool = True):
    """Wrap ``iterable`` in a tqdm bar when ``on``; otherwise return it unchanged.

    ``total`` is passed explicitly so the bar shows a percentage, not just a counter;
    ``leave=False`` keeps one bar per rung from scrolling the output, and
    ``mininterval=0.2`` stops tqdm redrawing once per node on a 400 000-node rung.
    """
    if not on:
        return iterable
    tqdm = _load()
    if tqdm is None:
        return iterable
    return tqdm(iterable, desc=desc, total=total, leave=False,
                disable=not enabled(), mininterval=0.2)


def open_bar(desc: str, total: int | None = None):
    """A bare tqdm bar object (``update``/``close``), or ``None`` when tqdm is missing.

    Used by the Rust backend, which reports progress through a callback instead of
    iterating in Python.
    """
    tqdm = _load()
    if tqdm is None or not enabled():
        return None
    return tqdm(total=total, desc=desc, leave=False, mininterval=0.2)
