"""Subject-level statistics used by the v1.0 cross-subject analysis.

The v1.0 publication reports:

- Friedman test across the four contrast conditions, with Kendall's W as effect
  size, on subject-level metrics;
- a per-subject OLS slope against ``log2(contrast)``, summarised by its median,
  the number of positive slopes and a one-sided Wilcoxon signed-rank test;
- cluster-based sign-flip permutation tests for time series (implemented in
  :mod:`ibl_mos.metrics` and re-exported here).

This module implements the subject-level parts and reproduces the published
numbers exactly from ``results/cross_session_MOs/tables/`` (see
``tests/test_stats.py``).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import friedmanchisquare, wilcoxon

from ibl_mos import config
from ibl_mos.metrics import (  # re-exported: v1.0 cluster-permutation machinery
    cluster_permutation_test,
    cluster_permutation_test_missing,
    find_positive_clusters,
)

__all__ = [
    "FriedmanResult",
    "SlopeSummary",
    "friedman_with_effect_size",
    "kendall_w",
    "subject_condition_matrix",
    "log2_contrast_slopes",
    "summarise_slopes",
    "bootstrap_ci",
    "cluster_permutation_test",
    "cluster_permutation_test_missing",
    "find_positive_clusters",
]


@dataclass(frozen=True)
class FriedmanResult:
    """Friedman test plus Kendall's W (concordance)."""

    statistic: float
    pvalue: float
    kendall_w: float
    n_subjects: int
    n_conditions: int


@dataclass(frozen=True)
class SlopeSummary:
    """Summary of subject-level contrast slopes."""

    median_slope: float
    n_positive: int
    n_subjects: int
    wilcoxon_pvalue: float


def kendall_w(chi_square: float, n_subjects: int, n_conditions: int) -> float:
    """Kendall's W from a Friedman chi-square: ``chi2 / (n * (k - 1))``."""

    if n_subjects <= 0 or n_conditions < 2:
        raise ValueError("need n_subjects > 0 and n_conditions >= 2")
    return float(chi_square) / (n_subjects * (n_conditions - 1))


def friedman_with_effect_size(matrix: np.ndarray) -> FriedmanResult:
    """Friedman test over columns of an ``(n_subjects, n_conditions)`` matrix.

    Rows must be subjects and columns the repeated contrast conditions; each
    row is one subject's values across conditions.
    """

    matrix = np.asarray(matrix, dtype=float)
    if matrix.ndim != 2:
        raise ValueError("matrix must be (n_subjects, n_conditions)")
    n_subjects, n_conditions = matrix.shape
    if n_subjects < 2 or n_conditions < 2:
        raise ValueError("need at least 2 subjects and 2 conditions")
    if np.isnan(matrix).any():
        raise ValueError("Friedman test cannot handle missing values")

    result = friedmanchisquare(*[matrix[:, j] for j in range(n_conditions)])
    return FriedmanResult(
        statistic=float(result.statistic),
        pvalue=float(result.pvalue),
        kendall_w=kendall_w(float(result.statistic), n_subjects, n_conditions),
        n_subjects=n_subjects,
        n_conditions=n_conditions,
    )


def subject_condition_matrix(
    table: pd.DataFrame,
    value_column: str,
    *,
    subject_column: str = "subject",
    condition_column: str = "contrast",
    subjects: list | None = None,
    conditions: list[float] | None = None,
) -> tuple[np.ndarray, list, list[float]]:
    """Pivot a long subject x condition table into a matrix.

    Returns ``(matrix, subjects, conditions)`` with rows ordered by subject name
    and columns ordered by ``conditions`` (default: ``config.CONTRASTS``).
    Raises if the table is missing a subject x condition cell.
    """

    conditions = list(config.CONTRASTS) if conditions is None else list(conditions)
    pivot = table.pivot(index=subject_column, columns=condition_column, values=value_column)
    missing = [c for c in conditions if c not in pivot.columns]
    if missing:
        raise KeyError(f"missing contrast columns: {missing}")
    pivot = pivot[conditions]
    if subjects is not None:
        pivot = pivot.loc[list(subjects)]
    if pivot.isna().any().any():
        raise ValueError("subject x condition table has missing cells")
    return pivot.to_numpy(dtype=float), list(pivot.index), conditions


def log2_contrast_slopes(
    matrix: np.ndarray,
    contrasts: list[float] | None = None,
) -> np.ndarray:
    """Per-subject OLS slope of the metric against centred log2(contrast)."""

    matrix = np.asarray(matrix, dtype=float)
    contrasts = list(config.CONTRASTS) if contrasts is None else list(contrasts)
    if matrix.shape[1] != len(contrasts):
        raise ValueError("matrix columns must match the number of contrasts")
    log2_c = np.log2(np.asarray(contrasts, dtype=float))
    centered = log2_c - log2_c.mean()
    return matrix @ centered / np.sum(centered**2)


def summarise_slopes(slopes: np.ndarray, *, alternative: str = "greater") -> SlopeSummary:
    """Median slope, count of positive slopes and one-sided Wilcoxon p-value."""

    slopes = np.asarray(slopes, dtype=float)
    if slopes.size < 2:
        raise ValueError("need at least 2 subject slopes")
    pvalue = float(wilcoxon(slopes, alternative=alternative).pvalue)
    return SlopeSummary(
        median_slope=float(np.median(slopes)),
        n_positive=int(np.sum(slopes > 0)),
        n_subjects=int(slopes.size),
        wilcoxon_pvalue=pvalue,
    )


def bootstrap_ci(
    values: np.ndarray,
    *,
    statistic=np.mean,
    n_boot: int | None = None,
    confidence: float = 0.95,
    seed: int | None = None,
) -> tuple[float, float]:
    """Percentile bootstrap confidence interval of ``statistic(values)``."""

    values = np.asarray(values, dtype=float)
    if values.size < 2:
        raise ValueError("need at least 2 values")
    n_boot = config.BOOTSTRAP_N if n_boot is None else int(n_boot)
    seed = config.RANDOM_SEED if seed is None else int(seed)

    rng = np.random.default_rng(seed)
    stats = np.empty(n_boot, dtype=float)
    n = values.size
    for i in range(n_boot):
        stats[i] = statistic(values[rng.integers(0, n, size=n)])

    alpha = (1.0 - float(confidence)) / 2.0
    lo, hi = np.quantile(stats, [alpha, 1.0 - alpha])
    return float(lo), float(hi)
