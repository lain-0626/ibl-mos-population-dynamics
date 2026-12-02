"""Population-state dynamics: separation, excursion and PCA.

The functions re-export the v1.0 primitives from :mod:`ibl_mos.metrics`
(normalization, left-right RMS separation, contrast slopes) and add the pieces
that previously existed only inside notebook ``06``:

- :func:`population_excursion` — RMS distance of each time point of a
  population trajectory from its baseline centroid (notebook 06, cell 29);
- :func:`excursion_by_condition` — the same metric per contrast x side;
- :func:`pca_basis` / :func:`project` — a deterministic SVD-based PCA basis used
  to visualise trajectories in a shared low-dimensional space.

Nothing here changes a v1.0 number: the excursion formula is copied verbatim
from the notebook, and the PCA is only a visualisation aid (the formal
separation metric stays full-dimensional, as in the publication).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

from ibl_mos import config
from ibl_mos.metrics import (  # re-exported: the v1.0 analysis primitives
    apply_normalization,
    baseline_correct_separation,
    contrast_slope,
    left_right_separation,
    normalize_trials,
    separation_by_contrast,
)

__all__ = [
    "ExcursionMetrics",
    "rms_distance",
    "population_excursion",
    "excursion_by_condition",
    "PcaBasis",
    "pca_basis",
    "project",
    "normalize_trials",
    "apply_normalization",
    "left_right_separation",
    "separation_by_contrast",
    "baseline_correct_separation",
    "contrast_slope",
]


@dataclass(frozen=True)
class ExcursionMetrics:
    """Excursion timecourses for one contrast x side condition."""

    euclidean: np.ndarray
    euclidean_baseline_corrected: np.ndarray
    rms: np.ndarray
    rms_baseline_corrected: np.ndarray
    baseline_rms: float


@dataclass(frozen=True)
class PcaBasis:
    """SVD-based PCA basis of a population activity matrix."""

    components: np.ndarray  # (n_components, n_units)
    mean: np.ndarray  # (n_units,)
    explained_variance_ratio: np.ndarray  # (n_components,)


def rms_distance(a: np.ndarray, b: np.ndarray, axis: int = -1) -> np.ndarray:
    """Root-mean-square distance between ``a`` and ``b`` along ``axis``."""

    return np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2, axis=axis))


def population_excursion(
    trajectory: np.ndarray,
    baseline_bins: np.ndarray | slice,
) -> ExcursionMetrics:
    """RMS excursion of a ``(n_time, n_units)`` trajectory from its baseline state.

    This reproduces notebook 06 (cell 29) exactly: the baseline centroid is the
    mean over ``baseline_bins``; the evoked excursion at each time point is the
    Euclidean norm (and the RMS across units) of the difference between the
    trajectory and that centroid.
    """

    trajectory = np.asarray(trajectory, dtype=float)
    if trajectory.ndim != 2:
        raise ValueError("trajectory must be (n_time, n_units)")

    baseline_centroid = trajectory[baseline_bins].mean(axis=0)
    difference = trajectory - baseline_centroid[None, :]

    euclidean = np.linalg.norm(difference, axis=1)
    rms = np.sqrt(np.mean(difference**2, axis=1))

    euclidean_baseline = float(euclidean[baseline_bins].mean())
    rms_baseline = float(rms[baseline_bins].mean())

    return ExcursionMetrics(
        euclidean=euclidean,
        euclidean_baseline_corrected=euclidean - euclidean_baseline,
        rms=rms,
        rms_baseline_corrected=rms - rms_baseline,
        baseline_rms=rms_baseline,
    )


def excursion_by_condition(
    trajectories: Mapping[tuple[float, str], np.ndarray],
    baseline_bins: np.ndarray | slice,
) -> dict[float, dict[str, ExcursionMetrics]]:
    """Apply :func:`population_excursion` to a ``(contrast, side) -> trajectory`` map."""

    out: dict[float, dict[str, ExcursionMetrics]] = {
        contrast: {} for contrast in config.CONTRASTS
    }
    for (contrast, side), trajectory in trajectories.items():
        out.setdefault(float(contrast), {})[str(side)] = population_excursion(
            trajectory, baseline_bins
        )
    return out


def pca_basis(activity: np.ndarray, n_components: int | None = None) -> PcaBasis:
    """Deterministic SVD-based PCA of an ``(n_observations, n_units)`` matrix.

    Returns the unit-space components, the column mean and the explained
    variance ratios (``s**2 / sum(s**2)``). No whitening is applied; the basis
    is only used for visualisation, matching the role of PCA in v1.0.
    """

    activity = np.asarray(activity, dtype=float)
    if activity.ndim != 2:
        raise ValueError("activity must be (n_observations, n_units)")

    mean = activity.mean(axis=0)
    centered = activity - mean[None, :]

    _, singular_values, vt = np.linalg.svd(centered, full_matrices=False)
    if n_components is not None:
        n_components = int(n_components)
        if not 1 <= n_components <= len(singular_values):
            raise ValueError("n_components out of range")
        vt = vt[:n_components]
        singular_values = singular_values[:n_components]

    variance = singular_values**2
    total = float(variance.sum())
    if total == 0.0:
        ratios = np.zeros_like(variance)
    else:
        ratios = variance / total

    return PcaBasis(
        components=vt,
        mean=mean,
        explained_variance_ratio=ratios,
    )


def project(activity: np.ndarray, basis: PcaBasis) -> np.ndarray:
    """Project ``(n_observations, n_units)`` activity onto a :class:`PcaBasis`."""

    activity = np.asarray(activity, dtype=float)
    return (activity - basis.mean[None, :]) @ basis.components.T
