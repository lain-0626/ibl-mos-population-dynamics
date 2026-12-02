"""Aim 1 pilot: single-trial encoding model + variance decomposition.

Minimal, frozen per plan-v0.2:
  * trial-wise cross-validation (5-fold outer, 3-fold inner nested CV for ridge alpha)
  * design matrix: stimulus side, log2 contrast (+ 0% indicator), choice, prior,
    reaction time, trial history (previous reward/choice)
  * multi-output ridge regression of the population response at each 20-ms time bin
  * variance decomposition by leave-one-block-out CV R^2 differences
  * primary window = movement-safe 0.07-0.31 s (plan-v0.2); full 0-0.56 s descriptive

Response basis: firing rates (Hz) at each stimulus-aligned bin; per-unit z-scoring is
done *inside each training fold* to avoid test-set leakage.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from ibl_mos import config, data

# Model blocks (column names into the design matrix).
BLOCKS = {
    "stimulus": ["side", "log2_contrast", "zero_contrast"],
    "choice": ["choice"],
    "movement": ["rt_z"],
    "prior": ["prior"],
    "history": ["prev_reward", "prev_choice"],
}
JOINT = [c for block in BLOCKS.values() for c in block]

ALPHA_GRID = (0.1, 1.0, 10.0, 100.0)
OUTER_FOLDS = 5
INNER_FOLDS = 3
RANDOM_SEED = 20261202
PRIMARY_WINDOW_S = (0.07, 0.31)
FULL_WINDOW_S = (0.0, 0.56)


@dataclass
class SessionEncodingData:
    session_id: str
    subject: str
    n_units: int
    n_trials: int
    sides: np.ndarray           # +1 left / -1 right (stimulus)
    contrasts: np.ndarray       # percent
    choice: np.ndarray          # +1 = left/clockwise, -1 = right/counter
    prior: np.ndarray           # probability_left centred
    rt_z: np.ndarray
    prev_reward: np.ndarray
    prev_choice: np.ndarray
    rates_hz: np.ndarray        # (n_trials, n_units, n_bins)
    time_s: np.ndarray
    choice_mapping_agreement: float


def _choice_sign(trials: pd.DataFrame, sides: np.ndarray) -> tuple[np.ndarray, float]:
    """Map mouse_wheel_choice to a left(+1)/right(-1) sign, verified via reward.

    The mapping is checked on rewarded trials (choice == stimulus side there); if the
    agreement is below 0.9 the session is rejected rather than guessed.
    """

    choice_raw = trials["mouse_wheel_choice"].astype(str).str.strip().str.lower().to_numpy()
    rewarded = np.asarray(trials["is_mouse_rewarded"], dtype=bool)
    clockwise = choice_raw == "clockwise"
    left = sides > 0
    # Hypothesis: clockwise == left.  Count rewarded agreement.
    agree_cw_left = np.mean(clockwise[rewarded] == left[rewarded])
    if agree_cw_left >= 0.9:
        sign = np.where(clockwise, 1.0, -1.0)
        agreement = float(agree_cw_left)
    elif 1.0 - agree_cw_left >= 0.9:
        sign = np.where(clockwise, -1.0, 1.0)
        agreement = float(1.0 - agree_cw_left)
    else:
        raise ValueError(
            f"ambiguous choice mapping (rewarded agreement={agree_cw_left:.3f})"
        )
    return sign, agreement


def load_session_encoding(session_id: str, subject: str) -> SessionEncodingData:
    sd = data.load_cached_session(session_id)
    trials = sd.trials
    contrasts = np.asarray(trials["gabor_stimulus_contrast"], dtype=float)
    sides_str = data.stimulus_sides(trials)
    sides = np.where(sides_str == "left", 1.0, -1.0)
    choice, agreement = _choice_sign(trials, sides)
    rewarded = np.asarray(trials["is_mouse_rewarded"], dtype=bool)
    prior = np.asarray(trials["probability_left"], dtype=float) - 0.5
    rt = data.reaction_times(trials)

    # Trial history from the previous valid trial in chronological order.
    order = np.argsort(np.asarray(trials["trial_index"], dtype=int))
    prev_reward = np.zeros(len(trials))
    prev_choice = np.zeros(len(trials))
    prev_reward[order[1:]] = np.where(rewarded[order[:-1]], 1.0, -1.0)
    prev_choice[order[1:]] = choice[order[:-1]]

    onsets = np.asarray(trials["gabor_stimulus_onset_time"], dtype=float)
    counts, edges = data.bin_spike_counts(sd.spike_times, onsets)
    time_s = data.time_bin_centers(edges)
    rates = counts / config.BIN_SIZE_S

    log_rt = np.log(np.clip(rt, 1e-3, None))
    rt_z = (log_rt - log_rt.mean()) / log_rt.std(ddof=1)

    return SessionEncodingData(
        session_id=session_id,
        subject=subject,
        n_units=int(len(sd.spike_times)),
        n_trials=int(len(trials)),
        sides=sides,
        contrasts=contrasts,
        choice=choice,
        prior=prior,
        rt_z=rt_z,
        prev_reward=prev_reward,
        prev_choice=prev_choice,
        rates_hz=rates,
        time_s=time_s,
        choice_mapping_agreement=agreement,
    )


def build_design(d: SessionEncodingData) -> tuple[np.ndarray, list[str]]:
    nonzero = d.contrasts > 0
    log2c = np.zeros(len(d.contrasts))
    log2c[nonzero] = np.log2(d.contrasts[nonzero])
    # Centre on the non-zero contrasts; 0% trials sit at the mean contrast value,
    # with the zero_contrast indicator absorbing the difference.
    mu = log2c[nonzero].mean()
    log2c = log2c - mu
    log2c[~nonzero] = 0.0

    columns = {
        "side": d.sides,
        "log2_contrast": log2c,
        "zero_contrast": (~nonzero).astype(float),
        "choice": d.choice,
        "prior": d.prior,
        "rt_z": d.rt_z,
        "prev_reward": d.prev_reward,
        "prev_choice": d.prev_choice,
    }
    X = np.column_stack([columns[name] for name in JOINT])
    return X, JOINT


def _ridge_fit(Xc: np.ndarray, Yc: np.ndarray, alpha: float) -> np.ndarray:
    p = Xc.shape[1]
    return np.linalg.solve(Xc.T @ Xc + alpha * np.eye(p), Xc.T @ Yc)


def _predict(X: np.ndarray, X_mean: np.ndarray, Y_mean: np.ndarray, W: np.ndarray) -> np.ndarray:
    return (X - X_mean) @ W + Y_mean


def _r2(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    ss_res = np.sum((y_true - y_pred) ** 2)
    ss_tot = np.sum((y_true - y_true.mean(axis=0, keepdims=True)) ** 2)
    return float(1.0 - ss_res / ss_tot) if ss_tot > 0 else np.nan


def _kfold_indices(n: int, k: int, rng: np.random.Generator) -> list[np.ndarray]:
    idx = rng.permutation(n)
    return [idx[i::k] for i in range(k)]


def _cv_r2_for_columns(
    X: np.ndarray,
    Y: np.ndarray,
    cols: list[int],
    outer_folds: list[np.ndarray],
    rng: np.random.Generator,
) -> float:
    """Trial-wise CV R^2 for one predictor set at one time bin."""

    n = X.shape[0]
    pred = np.zeros_like(Y)
    for test_idx in outer_folds:
        train_mask = np.ones(n, dtype=bool)
        train_mask[test_idx] = False
        X_train, Y_train = X[train_mask][:, cols], Y[train_mask]
        X_test, Y_test = X[test_idx][:, cols], Y[test_idx]

        X_mean = X_train.mean(axis=0)
        Y_mean = Y_train.mean(axis=0)
        y_std = Y_train.std(axis=0, ddof=1)
        y_std[y_std < 1e-6] = 1.0

        if len(cols) == 0:
            # Intercept-only baseline.
            pred[test_idx] = np.broadcast_to(Y_mean, Y_test.shape)
            continue

        Xc = X_train - X_mean
        Yc = (Y_train - Y_mean) / y_std

        # Inner CV to choose the ridge alpha (never on the outer test fold).
        inner = _kfold_indices(len(X_train), INNER_FOLDS, rng)
        inner_scores = np.zeros(len(ALPHA_GRID))
        for inner_test in inner:
            inner_mask = np.ones(len(X_train), dtype=bool)
            inner_test = np.asarray(inner_test)
            inner_mask[inner_test] = False
            Xi = Xc[inner_mask]
            Yi = Yc[inner_mask]
            Xi_mean = Xi.mean(axis=0)
            Yi_mean = Yi.mean(axis=0)
            Xv = Xc[inner_test]
            Yv = Yc[inner_test]
            for ai, alpha in enumerate(ALPHA_GRID):
                W = _ridge_fit(Xi - Xi_mean, Yi - Yi_mean, alpha)
                y_hat = (Xv - Xi_mean) @ W + Yi_mean
                inner_scores[ai] += _r2(Yv, y_hat)
        alpha = ALPHA_GRID[int(np.argmax(inner_scores))]

        W = _ridge_fit(Xc, Yc, alpha)
        y_hat_std = (X_test - X_mean) @ W
        pred[test_idx] = y_hat_std * y_std + Y_mean

    return _r2(Y, pred)


def run_session_encoding(
    session_id: str,
    subject: str,
    *,
    seed: int = RANDOM_SEED,
) -> dict:
    d = load_session_encoding(session_id, subject)
    X, names = build_design(d)
    rng = np.random.default_rng(seed)
    outer_folds = _kfold_indices(len(X), OUTER_FOLDS, rng)

    model_specs = {"M0": []}
    for block, cols in BLOCKS.items():
        model_specs[f"{block}"] = [names.index(c) for c in cols]
    joint_cols = [names.index(c) for c in JOINT]
    model_specs["joint"] = joint_cols
    for block, cols in BLOCKS.items():
        model_specs[f"joint_minus_{block}"] = [
            names.index(c) for c in JOINT if c not in cols
        ]

    time_s = d.time_s
    n_bins = len(time_s)
    r2 = {name: np.full(n_bins, np.nan) for name in model_specs}
    for ti in range(n_bins):
        Y = d.rates_hz[:, :, ti].astype(np.float64)
        for name, cols in model_specs.items():
            r2[name][ti] = _cv_r2_for_columns(X, Y, cols, outer_folds, rng)

    primary = (time_s >= PRIMARY_WINDOW_S[0]) & (time_s <= PRIMARY_WINDOW_S[1])
    full = (time_s >= FULL_WINDOW_S[0]) & (time_s <= FULL_WINDOW_S[1])

    window_r2 = {name: float(np.nanmean(values[primary])) for name, values in r2.items()}
    full_r2 = {name: float(np.nanmean(values[full])) for name, values in r2.items()}
    unique = {
        block: window_r2["joint"] - window_r2[f"joint_minus_{block}"]
        for block in BLOCKS
    }

    return {
        "session_id": session_id,
        "subject": subject,
        "n_units": d.n_units,
        "n_trials": d.n_trials,
        "choice_mapping_agreement": d.choice_mapping_agreement,
        "time_s": time_s,
        "r2_timecourse": r2,
        "window_r2": window_r2,
        "full_window_r2": full_r2,
        "unique_variance": unique,
    }
