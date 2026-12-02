"""Pin the v1.0 numeric contract of the configuration.

Every number here was taken from the published pipeline
(notebooks/06_cross-session_batch_analysis_MOs.ipynb cells 16/60E and README.md).
If a test fails, the refactor changed an analysis constant that underlies the
published results: that is a scientific decision, not a code change.
"""

from __future__ import annotations

import unittest

from ibl_mos import config


class TimeAxisContract(unittest.TestCase):
    def test_time_axis(self) -> None:
        self.assertEqual(config.TIME_START_S, -0.5)
        self.assertEqual(config.TIME_END_S, 1.0)
        self.assertEqual(config.BIN_SIZE_S, 0.020)
        self.assertEqual(config.SMOOTH_SIGMA_S, 0.040)

    def test_baseline_and_normalization(self) -> None:
        self.assertEqual(config.BASELINE_START_S, -0.35)
        self.assertEqual(config.BASELINE_END_S, -0.15)
        self.assertEqual(config.SOFT_NORMALIZATION_HZ, 5.0)

    def test_stimulus_conditions(self) -> None:
        self.assertEqual(config.CONTRASTS, [6.25, 12.5, 25.0, 100.0])
        self.assertEqual(config.SIDES, ["left", "right"])


class Aim0Contract(unittest.TestCase):
    def test_trial_filters(self) -> None:
        self.assertEqual(config.RT_MIN_S, 0.08)
        self.assertEqual(config.RT_MAX_S, 2.0)
        self.assertEqual(config.RT_MARGIN_S, 0.100)
        self.assertEqual(config.MIN_TRIALS_PER_SIDE, 3)
        self.assertEqual(config.RELIABLE_MIN_TRIALS_PER_SIDE, 10)

    def test_windows(self) -> None:
        self.assertEqual(config.LEGACY_CLUSTER_START_S, 0.07)
        self.assertEqual(config.LEGACY_CLUSTER_END_S, 0.55)
        self.assertEqual(tuple(config.EARLY_WINDOW_S), (0.07, 0.31))
        self.assertEqual(config.ONSET_START_S, 0.0)
        self.assertEqual(config.ONSET_END_S, 0.8)

    def test_statistics(self) -> None:
        self.assertEqual(config.BOOTSTRAP_N, 500)
        self.assertEqual(config.RANDOM_SEED, 20261126)
        self.assertEqual(config.CLUSTER_N_PERMUTATIONS, 5000)
        self.assertEqual(config.CLUSTER_FORMING_ALPHA, 0.05)
        self.assertEqual(config.CLUSTER_ALPHA, 0.05)
        self.assertEqual(config.CLUSTER_RANDOM_SEED, 20260812)


class ProvenanceContract(unittest.TestCase):
    def test_dataset_identity(self) -> None:
        self.assertEqual(config.DANDISET_ID, "000409")
        self.assertEqual(config.DANDISET_VERSION, "0.260309.1324")

    def test_prototype_session(self) -> None:
        self.assertEqual(
            config.PROTOTYPE_SESSION_ID, "4d8c7767-981c-4347-8e5e-5d5fffe38534"
        )
        self.assertEqual(
            config.PROTOTYPE_VISP_SESSION_ID,
            "e349a2e7-50a3-47ca-bc45-20d1899854ec",
        )
        self.assertEqual(
            config.PROTOTYPE_DIR,
            config.REPO_ROOT / "data" / "derived" / "prototype_sessions"
            / config.PROTOTYPE_SESSION_ID,
        )

    def test_every_path_stays_inside_the_repository(self) -> None:
        paths = (
            config.PROTOTYPE_DIR,
            config.CACHED_SESSIONS_DIR,
            config.CROSS_TABLES_DIR,
            config.ELIGIBLE_SESSIONS_CSV,
            config.RESULTS_DIR,
        )
        root = str(config.REPO_ROOT.resolve())
        for path in paths:
            with self.subTest(path=str(path)):
                self.assertTrue(
                    str(path.resolve()).startswith(root),
                    f"{path} escapes the repository root {root}",
                )

    def test_rel_path_is_posix_and_relative(self) -> None:
        relative = config.rel_path(config.ELIGIBLE_SESSIONS_CSV)
        self.assertNotIn("\\", relative)
        self.assertFalse(relative.startswith("/"))


class FigureStyleContract(unittest.TestCase):
    def test_palette_covers_contrasts(self) -> None:
        self.assertEqual(config.FIG_DPI, 300)
        self.assertEqual(set(config.PALETTE), set(config.CONTRASTS))

    def test_side_colors(self) -> None:
        self.assertEqual(config.COLOR_LEFT, "#2166ac")
        self.assertEqual(config.COLOR_RIGHT, "#b2182b")


class DerivedDataLayout(unittest.TestCase):
    """The tracked inputs must exist where config.py says they do (P2b layout)."""

    def test_prototype_sessions_are_present(self) -> None:
        self.assertTrue(config.PROTOTYPE_DIR.is_dir(), config.PROTOTYPE_DIR)
        for name in (
            "selected_units.csv",
            "all_trials_metadata.csv",
            "valid_trials_metadata.csv",
            "selected_unit_spike_times.npz",
            "stimulus_aligned_spike_counts.npz",
        ):
            with self.subTest(file=name):
                self.assertTrue((config.PROTOTYPE_DIR / name).is_file())

    def test_inventory_and_tables_are_present(self) -> None:
        self.assertTrue(config.ELIGIBLE_SESSIONS_CSV.is_file(), config.ELIGIBLE_SESSIONS_CSV)
        self.assertTrue(config.CROSS_TABLES_DIR.is_dir(), config.CROSS_TABLES_DIR)
        self.assertTrue(
            (config.CROSS_TABLES_DIR / "cross_session_summary.csv").is_file()
        )

    def test_session_inventory_lives_under_derived(self) -> None:
        inventory = config.REPO_ROOT / "data" / "derived" / "session_inventory.csv"
        self.assertTrue(inventory.is_file(), inventory)


if __name__ == "__main__":
    unittest.main()
