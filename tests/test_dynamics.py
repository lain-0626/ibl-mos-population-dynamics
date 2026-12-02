"""Tests for population dynamics: separation, excursion and PCA."""

from __future__ import annotations

import unittest

import numpy as np

from ibl_mos import dynamics


class RmsDistance(unittest.TestCase):
    def test_analytic_value(self) -> None:
        a = np.array([[0.0, 0.0], [3.0, 4.0]])
        b = np.zeros_like(a)
        self.assertTrue(np.allclose(dynamics.rms_distance(a, b), [0.0, np.sqrt(12.5)]))
        self.assertTrue(np.allclose(dynamics.rms_distance(a, b, axis=1), [0.0, np.sqrt(12.5)]))


class PopulationExcursion(unittest.TestCase):
    def test_matches_definition_on_known_trajectory(self) -> None:
        # Baseline is exactly zero; one unit moves by 3, the other by 4.
        trajectory = np.array(
            [
                [0.0, 0.0],
                [0.0, 0.0],
                [3.0, 4.0],
                [0.0, 0.0],
            ]
        )
        metrics = dynamics.population_excursion(trajectory, slice(0, 2))
        self.assertTrue(np.allclose(metrics.rms, [0.0, 0.0, np.sqrt(12.5), 0.0]))
        self.assertTrue(np.allclose(metrics.euclidean, [0.0, 0.0, 5.0, 0.0]))
        self.assertAlmostEqual(metrics.baseline_rms, 0.0)

    def test_baseline_centroid_is_removed(self) -> None:
        # A constant offset must not count as excursion.
        trajectory = np.ones((6, 3)) * 7.0
        trajectory[3] += 2.0
        metrics = dynamics.population_excursion(trajectory, slice(0, 3))
        self.assertTrue(np.allclose(metrics.rms, [0.0, 0.0, 0.0, 2.0, 0.0, 0.0]))
        self.assertAlmostEqual(metrics.baseline_rms, 0.0)

    def test_baseline_corrected_variant(self) -> None:
        trajectory = np.zeros((6, 2))
        trajectory[2:] = 1.0
        metrics = dynamics.population_excursion(trajectory, slice(0, 2))
        self.assertTrue(np.allclose(metrics.rms_baseline_corrected, [0, 0, 1, 1, 1, 1]))

    def test_rejects_bad_shape(self) -> None:
        with self.assertRaises(ValueError):
            dynamics.population_excursion(np.zeros(5), slice(0, 2))


class PcaBasis(unittest.TestCase):
    def test_components_are_orthonormal(self) -> None:
        rng = np.random.default_rng(20261202)
        activity = rng.normal(size=(200, 8))
        basis = dynamics.pca_basis(activity, n_components=3)
        self.assertEqual(basis.components.shape, (3, 8))
        self.assertTrue(np.allclose(basis.components @ basis.components.T, np.eye(3), atol=1e-10))

    def test_explained_variance_ratios(self) -> None:
        rng = np.random.default_rng(7)
        # One dominant direction: ratios should be monotonically decreasing and sum <= 1.
        scores = rng.normal(size=(100, 4)) * np.array([5.0, 1.0, 0.5, 0.1])
        activity = scores @ rng.normal(size=(4, 4))
        basis = dynamics.pca_basis(activity, n_components=None)
        ratios = basis.explained_variance_ratio
        self.assertTrue(np.all(np.diff(ratios) <= 1e-12))
        self.assertTrue(0.0 < ratios.sum() <= 1.0 + 1e-12)

    def test_projection_is_centered(self) -> None:
        rng = np.random.default_rng(3)
        activity = rng.normal(size=(50, 6)) + 4.0
        basis = dynamics.pca_basis(activity, n_components=2)
        projected = dynamics.project(activity, basis)
        self.assertEqual(projected.shape, (50, 2))
        self.assertTrue(np.allclose(projected.mean(axis=0), 0.0, atol=1e-10))

    def test_out_of_range_components_raise(self) -> None:
        activity = np.random.default_rng(1).normal(size=(10, 3))
        with self.assertRaises(ValueError):
            dynamics.pca_basis(activity, n_components=4)


if __name__ == "__main__":
    unittest.main()
