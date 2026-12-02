"""Population metrics and resampling statistics for Aim 0.

The normalization and separation functions reproduce the v1.0 pipeline
(notebook 06, cells 57C/57E and the time-resolved contrast-slope cluster test,
cells 60C-60K) to machine precision on the prototype session.
"""

from __future__ import annotations

from typing import Iterable

import numpy as np
from scipy.stats import t as student_t

from ibl_mos import config


# --------------------------------------------------------------------------- normalization
def normalize_trials(
    rates_hz: np.ndarray,
    contrast_values: np.ndarray,
    time_centers_s: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """v1.0 'onset' normalization: baseline-centre + soft per-unit scaling.

    Parameters
    ----------
    rates_hz : (n_trials, n_units, n_bins) firing rates in Hz.
    contrast_values : (n_trials,) contrast in percent (only the four non-zero
        contrasts are used to define the contrast means / soft scale).
    time_centers_s : (n_bins,) bin centres relative to alignment.

    Returns
    -------
    normalized_trial_rates : (n_trials, n_units, n_bins)
    baseline_mean_hz : (n_units,)
    soft_scale_hz : (n_units,)
    """

    base = (time_centers_s >= config.BASELINE_START_S) & (
        time_centers_s < config.BASELINE_END_S
    )
    if not base.any():
        raise ValueError("baseline window contains no bins")

    baseline_mean_hz = rates_hz[:, :, base].mean(axis=(0, 2))

    # Contrast means pool the two stimulus sides together (v1.0 behaviour).
    contrast_means = []
    for contrast in config.CONTRASTS:
        mask = np.isclose(contrast_values, contrast)
        if not mask.any():
            raise ValueError(f"no trials for contrast {contrast}")
        contrast_means.append(rates_hz[mask].mean(axis=0))
    contrast_stack = np.stack(contrast_means, axis=0)

    unit_range = contrast_stack.max(axis=(0, 2)) - contrast_stack.min(axis=(0, 2))
    soft_scale_hz = unit_range + config.SOFT_NORMALIZATION_HZ

    normalized = (
        rates_hz - baseline_mean_hz[None, :, None]
    ) / soft_scale_hz[None, :, None]

    return normalized.astype(np.float32), baseline_mean_hz, soft_scale_hz


def apply_normalization(
    rates_hz: np.ndarray,
    baseline_mean_hz: np.ndarray,
    soft_scale_hz: np.ndarray,
) -> np.ndarray:
    """Apply a fixed (already fitted) normalization to new rates."""

    return (
        rates_hz - baseline_mean_hz[None, :, None]
    ) / soft_scale_hz[None, :, None]


# --------------------------------------------------------------------------- separation
def left_right_separation(
    normalized_trials: np.ndarray,
    sides: np.ndarray,
    time_index: int | slice | None = None,
) -> np.ndarray:
    """RMS left-right population separation over units.

    Returns (n_bins,) if time_index is None, else the selected bins.
    """

    if time_index is None:
        left = normalized_trials[sides == "left"].mean(axis=0)
        right = normalized_trials[sides == "right"].mean(axis=0)
        return np.sqrt(np.mean((left - right) ** 2, axis=0))

    left = normalized_trials[sides == "left"][:, :, time_index].mean(axis=0)
    right = normalized_trials[sides == "right"][:, :, time_index].mean(axis=0)
    return np.sqrt(np.mean((left - right) ** 2, axis=0))


def separation_by_contrast(
    normalized_trials: np.ndarray,
    sides: np.ndarray,
    contrast_values: np.ndarray,
) -> dict[float, np.ndarray]:
    """Separation timecourse for each of the four analysis contrasts."""

    out = {}
    for contrast in config.CONTRASTS:
        mask = np.isclose(contrast_values, contrast)
        out[contrast] = left_right_separation(normalized_trials[mask], sides[mask])
    return out


def baseline_correct_separation(
    separation: np.ndarray, time_centers_s: np.ndarray
) -> np.ndarray:
    base = (time_centers_s >= config.BASELINE_START_S) & (
        time_centers_s < config.BASELINE_END_S
    )
    return separation - separation[base].mean()


# --------------------------------------------------------------------------- contrast slope
def contrast_slope(sep_by_contrast: dict[float, np.ndarray]) -> np.ndarray:
    """OLS slope of separation on centred log2(contrast), per time bin."""

    log2_c = np.log2(np.asarray(config.CONTRASTS, dtype=float))
    centered = log2_c - log2_c.mean()
    ss = np.sum(centered ** 2)
    slopes = None
    for contrast, centered_c in zip(config.CONTRASTS, centered):
        sep = sep_by_contrast[contrast]
        if slopes is None:
            slopes = np.zeros_like(sep)
        slopes = slopes + centered_c * sep
    return slopes / ss


# --------------------------------------------------------------------------- bootstrap
def bootstrap_separation(
    normalized_trials: np.ndarray,
    left_idx: np.ndarray,
    right_idx: np.ndarray,
    time_index: int,
    n_boot: int,
    rng: np.random.Generator,
    min_trials: int = config.MIN_TRIALS_PER_SIDE,
) -> np.ndarray | None:
    """Bootstrap distribution of the separation at a single time bin."""

    if len(left_idx) < min_trials or len(right_idx) < min_trials:
        return None
    left = normalized_trials[left_idx][:, :, time_index]
    right = normalized_trials[right_idx][:, :, time_index]
    # Bootstrap via multinomial resampling counts (BLAS-friendly, low memory).
    weights_left = (
        rng.multinomial(len(left), np.full(len(left), 1.0 / len(left)), size=n_boot)
        / len(left)
    )
    weights_right = (
        rng.multinomial(len(right), np.full(len(right), 1.0 / len(right)), size=n_boot)
        / len(right)
    )
    left_boot = weights_left @ left
    right_boot = weights_right @ right
    return np.sqrt(np.mean((left_boot - right_boot) ** 2, axis=1))


def bootstrap_slope_curve(
    normalized_trials: np.ndarray,
    sides: np.ndarray,
    contrast_values: np.ndarray,
    rt: np.ndarray,
    time_centers_s: np.ndarray,
    *,
    premotor: bool,
    n_boot: int = config.BOOTSTRAP_N,
    rng: np.random.Generator,
    min_trials: int = config.MIN_TRIALS_PER_SIDE,
    trial_subset: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[float, np.ndarray], dict[float, np.ndarray]]:
    """Bootstrap contrast-slope timecourse (and per-contrast separations).

    For each time bin, a separate bootstrap resamples trials within each
    contrast x side among the eligible trials (all trials, or trials with
    RT > t + margin when ``premotor`` is True; optionally restricted further
    by ``trial_subset``).

    Returns
    -------
    slopes : (n_bins,) observed contrast slope (NaN where not computable)
    slope_boot : (n_bins, n_boot) bootstrap slopes (NaN where not computable)
    sep_obs : dict contrast -> (n_bins,) observed baseline-uncorrected separation
    sep_boot : dict contrast -> (n_bins, n_boot) bootstrap separation
    """

    n_trials = len(sides)
    n_bins = len(time_centers_s)
    slopes = np.full(n_bins, np.nan)
    slope_boot = np.full((n_bins, n_boot), np.nan)
    sep_obs = {c: np.full(n_bins, np.nan) for c in config.CONTRASTS}
    sep_boot = {c: np.full((n_bins, n_boot), np.nan) for c in config.CONTRASTS}
    log2_c = np.log2(np.asarray(config.CONTRASTS, dtype=float))
    centered = log2_c - log2_c.mean()
    ss = np.sum(centered ** 2)

    if trial_subset is None:
        trial_subset = np.ones(n_trials, dtype=bool)

    # Pre-compute eligible trial indices per (contrast, side) for every time bin.
    eligible: dict[int, dict[tuple[float, str], np.ndarray]] = {}
    for t_index, t_center in enumerate(time_centers_s):
        if premotor:
            keep = trial_subset & (rt > (t_center + config.RT_MARGIN_S))
        else:
            keep = trial_subset.copy()
        per_condition = {}
        for contrast in config.CONTRASTS:
            for side in config.SIDES:
                idx = np.where(
                    keep
                    & np.isclose(contrast_values, contrast)
                    & (sides == side)
                )[0]
                per_condition[(contrast, side)] = idx
        eligible[t_index] = per_condition

    for t_index, t_center in enumerate(time_centers_s):
        boot_sep = {}
        observed = {}
        ok = True
        for contrast in config.CONTRASTS:
            left_idx = eligible[t_index][(contrast, "left")]
            right_idx = eligible[t_index][(contrast, "right")]
            sep = bootstrap_separation(
                normalized_trials, left_idx, right_idx, t_index, n_boot, rng, min_trials
            )
            if sep is None:
                ok = False
                break
            boot_sep[contrast] = sep
            observed[contrast] = np.sqrt(
                np.mean(
                    (
                        normalized_trials[left_idx][:, :, t_index].mean(axis=0)
                        - normalized_trials[right_idx][:, :, t_index].mean(axis=0)
                    )
                    ** 2,
                    axis=0,
                )
            )
        if not ok:
            continue

        sep_obs_arr = np.stack([observed[c] for c in config.CONTRASTS], axis=0)
        slopes[t_index] = float(np.sum(centered * sep_obs_arr) / ss)
        boot_arr = np.stack([boot_sep[c] for c in config.CONTRASTS], axis=0)
        slope_boot[t_index] = np.sum(centered[:, None] * boot_arr, axis=0) / ss
        for contrast in config.CONTRASTS:
            sep_obs[contrast][t_index] = observed[contrast]
            sep_boot[contrast][t_index] = boot_sep[contrast]

    return slopes, slope_boot, sep_obs, sep_boot


def unbiased_energy(
    normalized_trials: np.ndarray,
    left_idx: np.ndarray,
    right_idx: np.ndarray,
    time_index: int,
    min_trials: int = config.MIN_TRIALS_PER_SIDE,
) -> tuple[float, float] | None:
    """Noise-corrected squared left-right separation (energy above sampling noise).

    The raw RMS separation contains a sampling-noise floor that grows like
    sqrt(1/n_left + 1/n_right), so it inflates whenever trial numbers drop
    (e.g. under a premotor trial filter).  This estimator removes the expected
    noise contribution from the squared separation:

        Q = mean_i[ (L_i - R_i)^2 - s2_L_i/n_L - s2_R_i/n_R ]

    and clips at zero.  Units are squared normalized activity.  Returns
    (Q, raw_rms) or None if a condition has too few trials.
    """

    if len(left_idx) < max(min_trials, 2) or len(right_idx) < max(min_trials, 2):
        return None
    left = normalized_trials[left_idx][:, :, time_index]
    right = normalized_trials[right_idx][:, :, time_index]
    diff = left.mean(axis=0) - right.mean(axis=0)
    noise = left.var(axis=0, ddof=1) / len(left) + right.var(axis=0, ddof=1) / len(right)
    q = float(np.mean(diff ** 2 - noise))
    raw = float(np.sqrt(np.mean(diff ** 2)))
    return max(q, 0.0), raw


def energy_slope_curve_point(
    normalized_trials: np.ndarray,
    sides: np.ndarray,
    contrast_values: np.ndarray,
    rt: np.ndarray,
    time_centers_s: np.ndarray,
    *,
    premotor: bool,
    min_trials: int = config.MIN_TRIALS_PER_SIDE,
    trial_subset: np.ndarray | None = None,
) -> tuple[np.ndarray, dict[float, np.ndarray], dict[float, np.ndarray], dict[float, np.ndarray]]:
    """Observed (noise-corrected) energy contrast slope and noise-floor diagnostics.

    Returns (slope (n_bins,), q_by_contrast, raw_by_contrast, noise_floor_by_contrast).
    """

    n_bins = len(time_centers_s)
    n_trials = len(sides)
    if trial_subset is None:
        trial_subset = np.ones(n_trials, dtype=bool)
    centered = np.log2(np.asarray(config.CONTRASTS, dtype=float))
    centered = centered - centered.mean()
    ss = np.sum(centered ** 2)
    slope = np.full(n_bins, np.nan)
    q_by_c = {c: np.full(n_bins, np.nan) for c in config.CONTRASTS}
    raw_by_c = {c: np.full(n_bins, np.nan) for c in config.CONTRASTS}
    floor_by_c = {c: np.full(n_bins, np.nan) for c in config.CONTRASTS}

    for t_index, t_center in enumerate(time_centers_s):
        if premotor:
            keep = trial_subset & (rt > (t_center + config.RT_MARGIN_S))
        else:
            keep = trial_subset.copy()
        vals = []
        ok = True
        for contrast in config.CONTRASTS:
            c_mask = np.isclose(contrast_values, contrast)
            left_idx = np.where(keep & c_mask & (sides == "left"))[0]
            right_idx = np.where(keep & c_mask & (sides == "right"))[0]
            res = unbiased_energy(
                normalized_trials, left_idx, right_idx, t_index, min_trials
            )
            if res is None:
                ok = False
                break
            q, raw = res
            left = normalized_trials[left_idx][:, :, t_index]
            right = normalized_trials[right_idx][:, :, t_index]
            noise = np.mean(
                left.var(axis=0, ddof=1) / len(left)
                + right.var(axis=0, ddof=1) / len(right)
            )
            vals.append(q)
            q_by_c[contrast][t_index] = q
            raw_by_c[contrast][t_index] = raw
            floor_by_c[contrast][t_index] = float(np.sqrt(max(noise, 0.0)))
        if ok:
            slope[t_index] = float(np.sum(centered * np.asarray(vals)) / ss)
    return slope, q_by_c, raw_by_c, floor_by_c


def subsample_energy_slope_curve(
    normalized_trials: np.ndarray,
    sides: np.ndarray,
    contrast_values: np.ndarray,
    rt: np.ndarray,
    time_centers_s: np.ndarray,
    *,
    premotor: bool,
    n_subsample: int = 300,
    rng: np.random.Generator,
    min_trials: int = config.MIN_TRIALS_PER_SIDE,
    trial_subset: np.ndarray | None = None,
) -> tuple[np.ndarray, dict[float, np.ndarray]]:
    """m-out-of-n subsampling distribution of the energy slope.

    Each subsample uses half of the eligible trials per condition.  For a
    smooth statistic Var(theta_half) ~ 2 * Var(theta_full), so the full-sample
    standard error is sd(subsample slopes) / sqrt(2).  This avoids the upward
    bias of bootstrap-with-replacement for a noise-corrected separation.

    Returns (slope (n_bins, n_subsample), q_subsample dict contrast ->
    (n_bins, n_subsample)).
    """

    n_bins = len(time_centers_s)
    n_trials = len(sides)
    if trial_subset is None:
        trial_subset = np.ones(n_trials, dtype=bool)
    centered = np.log2(np.asarray(config.CONTRASTS, dtype=float))
    centered = centered - centered.mean()
    ss = np.sum(centered ** 2)
    out = np.full((n_bins, n_subsample), np.nan)
    q_sub = {c: np.full((n_bins, n_subsample), np.nan) for c in config.CONTRASTS}

    for t_index, t_center in enumerate(time_centers_s):
        if premotor:
            keep = trial_subset & (rt > (t_center + config.RT_MARGIN_S))
        else:
            keep = trial_subset.copy()
        cond = {}
        ok = True
        for contrast in config.CONTRASTS:
            c_mask = np.isclose(contrast_values, contrast)
            left_idx = np.where(keep & c_mask & (sides == "left"))[0]
            right_idx = np.where(keep & c_mask & (sides == "right"))[0]
            if len(left_idx) < max(min_trials, 2) or len(right_idx) < max(min_trials, 2):
                ok = False
                break
            cond[contrast] = (left_idx, right_idx)
        if not ok:
            continue

        q_stack = np.empty((n_subsample, len(config.CONTRASTS)))
        plane = normalized_trials[:, :, t_index]  # (n_trials, n_units)
        for contrast, (left_idx, right_idx) in cond.items():
            k_l = max(3, len(left_idx) // 2)
            k_r = max(3, len(right_idx) // 2)
            picks_l = np.stack(
                [rng.choice(left_idx, size=k_l, replace=False) for _ in range(n_subsample)]
            )
            picks_r = np.stack(
                [rng.choice(right_idx, size=k_r, replace=False) for _ in range(n_subsample)]
            )
            left = plane[picks_l]  # n_sub x k_l x units
            right = plane[picks_r]
            mean_l = left.mean(axis=1)
            mean_r = right.mean(axis=1)
            var_l = left.var(axis=1, ddof=1)
            var_r = right.var(axis=1, ddof=1)
            q = np.mean(
                (mean_l - mean_r) ** 2 - var_l / k_l - var_r / k_r, axis=1
            )
            q_stack[:, config.CONTRASTS.index(contrast)] = q
            q_sub[contrast][t_index] = q
        out[t_index] = q_stack @ centered / ss
    return out, q_sub


# --------------------------------------------------------------------------- v1.0 cluster test
def compute_group_t_stat(values: np.ndarray) -> np.ndarray:
    n = values.shape[0]
    mean_values = values.mean(axis=0)
    std_values = values.std(axis=0, ddof=1)
    sem = std_values / np.sqrt(n)
    return np.divide(mean_values, sem, out=np.zeros_like(mean_values), where=sem > 0)


def find_positive_clusters(t_values: np.ndarray, threshold: float) -> list[np.ndarray]:
    above = t_values > threshold
    clusters: list[np.ndarray] = []
    current: list[int] = []
    for index, is_above in enumerate(above):
        if is_above:
            current.append(index)
        elif current:
            clusters.append(np.asarray(current, dtype=int))
            current = []
    if current:
        clusters.append(np.asarray(current, dtype=int))
    return clusters


def _group_t_stat_nan(matrix: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = np.sum(np.isfinite(matrix), axis=0)
    mean = np.nanmean(matrix, axis=0)
    std = np.nanstd(matrix, axis=0, ddof=1)
    sem = np.divide(
        std, np.sqrt(n), out=np.full_like(mean, np.nan), where=(n > 1) & (std > 0)
    )
    t_values = np.divide(mean, sem, out=np.zeros_like(mean), where=sem > 0)
    return t_values, n


def cluster_permutation_test_missing(
    slope_matrix: np.ndarray,
    time_s: np.ndarray,
    *,
    min_subjects: int = 12,
    n_permutations: int = config.CLUSTER_N_PERMUTATIONS,
    forming_alpha: float = config.CLUSTER_FORMING_ALPHA,
    seed: int = config.CLUSTER_RANDOM_SEED,
) -> dict:
    """Coverage-tolerant variant of the v1.0 cluster test.

    Some subject x time cells are NaN (e.g. a session has too few trials left
    under the premotor filter).  Time bins with fewer than ``min_subjects``
    finite subjects are dropped; the one-sample t statistic at each remaining
    time uses the available subjects.  The cluster-forming threshold uses the
    conservative df = ``min_subjects`` - 1 and the sign-flip permutation keeps
    one sign per subject across the whole timecourse (as in v1.0).
    """

    finite_counts = np.sum(np.isfinite(slope_matrix), axis=0)
    keep = finite_counts >= min_subjects
    matrix = slope_matrix[:, keep]
    times = time_s[keep]
    n_subjects = matrix.shape[0]
    if n_subjects < 3 or matrix.shape[1] < 2:
        return {
            "time_s": times,
            "t_values": np.array([]),
            "clusters": [],
            "threshold": np.nan,
            "n_subjects": n_subjects,
            "finite_counts": finite_counts[keep],
            "null_max_mass": np.array([]),
        }

    t_threshold = student_t.ppf(1.0 - forming_alpha, df=max(min_subjects - 1, 2))
    observed_t, _ = _group_t_stat_nan(matrix)
    clusters = find_positive_clusters(observed_t, t_threshold)
    cluster_masses = [float(observed_t[c].sum()) for c in clusters]

    rng = np.random.default_rng(seed)
    null_max_mass = np.zeros(n_permutations)
    for i in range(n_permutations):
        signs = rng.choice([-1.0, 1.0], size=(n_subjects, 1))
        permuted_t, _ = _group_t_stat_nan(matrix * signs)
        perm_clusters = find_positive_clusters(permuted_t, t_threshold)
        if not perm_clusters:
            null_max_mass[i] = 0.0
        else:
            null_max_mass[i] = max(float(permuted_t[c].sum()) for c in perm_clusters)

    p_values = [
        (1 + np.sum(null_max_mass >= mass)) / (n_permutations + 1)
        for mass in cluster_masses
    ]

    return {
        "time_s": times,
        "t_values": observed_t,
        "clusters": clusters,
        "cluster_masses": cluster_masses,
        "p_values": p_values,
        "threshold": float(t_threshold),
        "n_subjects": n_subjects,
        "finite_counts": finite_counts[keep],
        "null_max_mass": null_max_mass,
    }


def cluster_permutation_test(
    slope_matrix: np.ndarray,
    time_s: np.ndarray,
    *,
    n_permutations: int = config.CLUSTER_N_PERMUTATIONS,
    forming_alpha: float = config.CLUSTER_FORMING_ALPHA,
    seed: int = config.CLUSTER_RANDOM_SEED,
) -> dict:
    """v1.0 cluster-based sign-flip permutation test (one-sided positive).

    ``slope_matrix`` is subjects x time.  Rows with any non-finite value are
    dropped (caller is responsible for the time selection).
    """

    keep_time = np.all(np.isfinite(slope_matrix), axis=0)
    matrix = slope_matrix[:, keep_time]
    times = time_s[keep_time]
    n_subjects = matrix.shape[0]
    if n_subjects < 3 or matrix.shape[1] < 2:
        return {
            "time_s": times,
            "t_values": np.array([]),
            "clusters": [],
            "threshold": np.nan,
            "n_subjects": n_subjects,
            "null_max_mass": np.array([]),
        }

    t_threshold = student_t.ppf(1.0 - forming_alpha, df=n_subjects - 1)
    observed_t = compute_group_t_stat(matrix)
    clusters = find_positive_clusters(observed_t, t_threshold)
    cluster_masses = [float(observed_t[c].sum()) for c in clusters]

    rng = np.random.default_rng(seed)
    null_max_mass = np.zeros(n_permutations)
    for i in range(n_permutations):
        signs = rng.choice([-1.0, 1.0], size=(n_subjects, 1))
        permuted_t = compute_group_t_stat(matrix * signs)
        perm_clusters = find_positive_clusters(permuted_t, t_threshold)
        if not perm_clusters:
            null_max_mass[i] = 0.0
        else:
            null_max_mass[i] = max(float(permuted_t[c].sum()) for c in perm_clusters)

    p_values = [
        (1 + np.sum(null_max_mass >= mass)) / (n_permutations + 1)
        for mass in cluster_masses
    ]

    return {
        "time_s": times,
        "t_values": observed_t,
        "clusters": clusters,
        "cluster_masses": cluster_masses,
        "p_values": p_values,
        "threshold": float(t_threshold),
        "n_subjects": n_subjects,
        "null_max_mass": null_max_mass,
    }


# --------------------------------------------------------------------------- summaries
def window_mean(values: np.ndarray, time_s: np.ndarray, lo: float, hi: float) -> float:
    mask = (time_s >= lo) & (time_s <= hi)
    return float(np.nanmean(values[mask]))


def window_mask(time_s: np.ndarray, lo: float, hi: float) -> np.ndarray:
    return (time_s >= lo) & (time_s <= hi)


def sem(values: np.ndarray, axis: int = 0) -> np.ndarray:
    return np.nanstd(values, axis=axis, ddof=1) / np.sqrt(
        np.sum(np.isfinite(values), axis=axis)
    )
