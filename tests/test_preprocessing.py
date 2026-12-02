"""Tests for trial/unit quality control.

The regression test re-derives the published valid-trial set (545 trials for
the MOs prototype session) from the full trial table, so the QC rules cannot
drift silently.
"""

from __future__ import annotations

import unittest

import numpy as np
import pandas as pd

from ibl_mos import config, preprocessing


class ValidTrialRegression(unittest.TestCase):
    """v1.0 definition applied to the tracked prototype-session tables."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.all_trials = pd.read_csv(config.PROTOTYPE_DIR / "all_trials_metadata.csv")
        cls.published_valid = pd.read_csv(
            config.PROTOTYPE_DIR / "valid_trials_metadata.csv"
        )

    def test_reproduces_published_valid_trial_set(self) -> None:
        out = preprocessing.valid_trials(self.all_trials)
        self.assertEqual(len(out), len(self.published_valid))
        self.assertEqual(
            set(out["trial_index"].tolist()),
            set(self.published_valid["trial_index"].tolist()),
        )

    def test_reaction_time_within_published_window(self) -> None:
        out = preprocessing.valid_trials(self.all_trials)
        self.assertIn(preprocessing.REACTION_TIME_COLUMN, out.columns)
        self.assertTrue(np.all(out[preprocessing.REACTION_TIME_COLUMN] >= config.RT_MIN_S))
        self.assertTrue(np.all(out[preprocessing.REACTION_TIME_COLUMN] <= config.RT_MAX_S))

    def test_custom_window_narrows_the_set(self) -> None:
        narrow = preprocessing.valid_trials(self.all_trials, rt_min=0.2, rt_max=0.5)
        self.assertGreater(len(narrow), 0)
        self.assertLess(len(narrow), len(self.published_valid))
        self.assertTrue(narrow[preprocessing.REACTION_TIME_COLUMN].between(0.2, 0.5).all())

    def test_qc_table_matches_filter(self) -> None:
        qc = preprocessing.trial_qc_table(self.all_trials)
        self.assertEqual(int(qc["is_valid_trial"].sum()), len(self.published_valid))
        self.assertTrue(bool(qc.loc[qc["is_valid_trial"], "rt_in_range"].all()))
        self.assertTrue(bool(qc.loc[qc["is_valid_trial"], "has_required_events"].all()))

    def test_missing_event_column_raises(self) -> None:
        without_feedback = self.all_trials.drop(columns=["feedback_time"])
        with self.assertRaises(KeyError):
            preprocessing.valid_trials(without_feedback)


class UnitQualityControl(unittest.TestCase):
    def test_all_selected_units_are_high_quality(self) -> None:
        units = pd.read_csv(config.PROTOTYPE_DIR / "selected_units.csv")
        kept = preprocessing.high_quality_units(units)
        self.assertEqual(len(kept), len(units))
        self.assertTrue(len(kept) > 0)

    def test_filters_low_quality_scores(self) -> None:
        units = pd.DataFrame({"ibl_quality_score": [1.0, 1.0, 0.5, 0.0], "unit_index": range(4)})
        kept = preprocessing.high_quality_units(units)
        self.assertEqual(kept["unit_index"].tolist(), [0, 1])

    def test_missing_score_column_raises(self) -> None:
        with self.assertRaises(KeyError):
            preprocessing.high_quality_units(pd.DataFrame({"unit_index": [0]}))


class SpikeBinningSmoke(unittest.TestCase):
    def test_counts_sum_matches_spikes_in_window(self) -> None:
        # One unit, one trial aligned at t=0: spikes at 0.01, 0.03 and 0.50 s are
        # all inside the v1.0 window (-0.5 .. 1.0 s).
        spike_times = [np.array([0.01, 0.03, 0.50])]
        counts, edges = preprocessing.bin_spike_counts(
            spike_times, onsets=np.array([0.0])
        )
        self.assertEqual(counts.shape, (1, 1, len(edges) - 1))
        self.assertEqual(int(counts.sum()), 3)


if __name__ == "__main__":
    unittest.main()
