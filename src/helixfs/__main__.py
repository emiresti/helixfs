"""Allow running HelixFS via `python -m helixfs`."""

from __future__ import annotations

import sys

from helixfs.cli import main

if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
