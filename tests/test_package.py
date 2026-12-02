"""Smoke-test the importable package surface after the src/ refactor.

These tests must stay cheap: they import the modules and check names, they do
not load data, fit models or draw figures.
"""

from __future__ import annotations

import importlib
import os
import unittest

# Keep matplotlib headless; plotting.py imports pyplot at module level.
os.environ.setdefault("MPLBACKEND", "Agg")

import ibl_mos  # noqa: E402


class PackageSurface(unittest.TestCase):
    def test_every_exported_module_imports(self) -> None:
        for name in ibl_mos.__all__:
            with self.subTest(module=name):
                module = importlib.import_module(f"ibl_mos.{name}")
                self.assertIsNotNone(module)

    def test_internal_modules_find_the_package(self) -> None:
        """data/metrics/plotting/encoding import ``from ibl_mos import config``."""

        config = importlib.import_module("ibl_mos.config")
        for name in ("data", "metrics", "plotting", "encoding"):
            with self.subTest(module=name):
                module = importlib.import_module(f"ibl_mos.{name}")
                self.assertIs(module.config, config)

    def test_config_exposes_dandiset_identity(self) -> None:
        config = importlib.import_module("ibl_mos.config")
        self.assertEqual(config.DANDISET_ID, "000409")


if __name__ == "__main__":
    unittest.main()
