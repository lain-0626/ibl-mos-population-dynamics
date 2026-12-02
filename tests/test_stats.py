"""Tests for the subject-level statistics.

The regression class reproduces the published numbers in
``results/cross_session_MOs/tables/magnitude_statistics.csv`` exactly from the
subject x condition table, so a refactor cannot silently change the reported
statistics:

- excursion: Friedman chi2 = 46.2, Kendall's W = 0.8556, median slope = 0.015812,
  18/18 positive slopes, Wilcoxon p = 3.81e-06;
- separation: Friedman chi2 = 38.4667, Kendall's W = 0.7123, median slope =
  0.015711, 17/18 positive slopes, Wilcoxon p = 7.63e-06.
"""

from __future__ import annotations

import unittest

import numpy as np
import pandas as pd
from scipy.stats import friedmanchisquare

from ibl_mos import config, stats

TABLES = config.CROSS_TABLES_DIR


class FriedmanUnit(unittest.TestCase):
    def test_matches_scipy_and_kendall_definition(self) -> None:
        rng = np.random.default_rng(20261202)
        matrix = rng.normal(size=(12, 4))
        result = stats.friedman_with_effect_size(matrix)
        reference = friedmanchisquare(*[matrix[:, j] for j in range(4)])
        self.assertAlmostEqual(result.statistic, reference.statistic, places=12)
        self.assertAlmostEqual(result.pvalue, reference.pvalue, places=12)
        self.assertAlmostEqual(
            result.kendall_w, reference.statistic / (12 * (4 - 1)), places=12
        )
        self.assertEqual((result.n_subjects, result.n_conditions), (12, 4))

    def test_rejects_nan(self) -> None:
        with self.assertRaises(ValueError):
            stats.friedman_with_effect_size(np.array([[1.0, np.nan], [2.0, 3.0]]))

    def test_rejects_bad_shape(self) -> None:
        with self.assertRaises(ValueError):
            stats.friedman_with_effect_size(np.zeros(4))

    def test_slopes_on_perfect_linear_data(self) -> None:
        contrasts = list(config.CONTRASTS)
        log2_c = np.log2(np.asarray(contrasts, dtype=float))
        centered = log2_c - log2_c.mean()
        matrix = np.vstack([centered * 0.5, centered * -0.5])
        slopes = stats.log2_contrast_slopes(matrix)
        self.assertTrue(np.allclose(slopes, [0.5, -0.5]))

    def test_bootstrap_ci_is_deterministic_and_brackets_mean(self) -> None:
        values = np.arange(20, dtype=float)
        first = stats.bootstrap_ci(values, n_boot=200, seed=20261202)
        second = stats.bootstrap_ci(values, n_boot=200, seed=20261202)
        self.assertEqual(first, second)
        self.assertLessEqual(first[0], values.mean())
        self.assertGreaterEqual(first[1], values.mean())


class V10Regression(unittest.TestCase):
    """Reproduce the published subject-level statistics exactly."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.table = pd.read_csv(TABLES / "subject_condition_summary.csv")
        cls.published = pd.read_csv(TABLES / "magnitude_statistics.csv").set_index("metric")

    def _check_metric(self, metric: str, value_column: str) -> None:
        matrix, subjects, conditions = stats.subject_condition_matrix(
            self.table, value_column
        )
        self.assertEqual(len(subjects), 18)
        self.assertEqual(conditions, list(config.CONTRASTS))

        friedman = stats.friedman_with_effect_size(matrix)
        slopes = stats.log2_contrast_slopes(matrix, conditions)
        summary = stats.summarise_slopes(slopes)
        published = self.published.loc[metric]

        self.assertAlmostEqual(friedman.statistic, published.friedman_chi2, delta=1e-9)
        self.assertAlmostEqual(friedman.pvalue, published.friedman_p, delta=1e-15)
        self.assertAlmostEqual(friedman.kendall_w, published.kendall_w, delta=1e-12)
        self.assertAlmostEqual(summary.median_slope, published.median_slope, delta=1e-12)
        self.assertEqual(summary.n_positive, int(published.n_positive_slopes))
        self.assertEqual(summary.n_subjects, int(published.n_subjects))
        self.assertAlmostEqual(summary.wilcoxon_pvalue, published.slope_wilcoxon_p, delta=1e-12)

    def test_excursion_statistics(self) -> None:
        self._check_metric("excursion", "mean_evoked_excursion_rms")

    def test_separation_statistics(self) -> None:
        self._check_metric("separation", "mean_evoked_separation_rms")

    def test_matrix_ordering(self) -> None:
        matrix, subjects, conditions = stats.subject_condition_matrix(
            self.table, "mean_evoked_excursion_rms"
        )
        self.assertEqual(subjects, sorted(subjects))
        self.assertEqual(conditions, list(config.CONTRASTS))
        self.assertEqual(matrix.shape, (18, 4))


if __name__ == "__main__":
    unittest.main()
