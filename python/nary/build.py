"""Build the Rust backend and copy it next to this file: ``python -m nary.build``.

Runs ``cargo build --release`` in the repo root and copies the cdylib
(``libnary.so`` / ``libnary.dylib`` / ``nary.dll``) into the package directory, where
``nary._rust`` finds it.  Set ``NARY_LIB`` to load a library from somewhere else.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

_LIB_NAMES = ("libnary.so", "libnary.dylib", "nary.dll")


def main() -> int:
    pkg = Path(__file__).resolve().parent
    root = pkg.parents[1]  # repo root (python/nary -> python -> repo)
    cmd = ["cargo", "build", "--release", "--manifest-path", str(root / "Cargo.toml")]
    print("+", " ".join(cmd))
    try:
        subprocess.check_call(cmd)
    except (OSError, subprocess.CalledProcessError) as exc:
        print(f"cargo build failed: {exc}", file=sys.stderr)
        return 1
    for name in _LIB_NAMES:
        src = root / "target" / "release" / name
        if src.exists():
            dst = pkg / name
            shutil.copyfile(src, dst)
            print(f"copied {src} -> {dst}")
            return 0
    print("no cdylib found in target/release", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
