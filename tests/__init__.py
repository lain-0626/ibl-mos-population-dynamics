"""Test support: make ``src/`` importable without installing the package.

The project environment has no editable install, and installing packages is not
allowed without an explicit decision, so the tests put ``src/`` on ``sys.path``
the same way ``scripts/*.py`` do.
"""

from __future__ import annotations

import sys
from pathlib import Path

_SRC = Path(__file__).resolve().parents[1] / "src"
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))
