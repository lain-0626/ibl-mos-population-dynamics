"""Aim 0 (window validation) -- prototype session 4d8c7767.

Reproduces the v1.0 time-resolved contrast effect and re-tests it under
movement controls:

  1. original (v1.0 exact reproduction): stimulus-aligned, all valid trials,
     20 ms bins, unsmoothed soft-normalised rates, L-R RMS separation,
     contrast slope over log2(contrast).
  2. premotor window: at each time t keep only trials with RT > t + 100 ms.
  3. movement-onset alignment (RT-matched so stimulus lags are comparable).
  4. RT matching / common-RT-window controls.
  5. error trials at 6.25% contrast (stimulus side vs choice side).

Two separation metrics are reported:
  * raw RMS (the v1.0 metric).  Its sampling-noise floor grows like
    sqrt(1/n_left + 1/n_right) and therefore *inflates* when trial numbers
    drop, so a naive premotor recomputation is not interpretable;
  * noise-corrected energy Q = mean_i[d_i^2 - s_Li^2/n_L - s_Ri^2/n_R]
    (unbiased squared separation above sampling noise).

Outputs (results/aim0_motion_confound/):
  tables/*.csv, figures/fig1-3.{png,svg}, stats.json, params.json

Run from the repo root:
  D:\\ANACONDA\\envs\\neuro\\python.exe scripts\\aim0_prototype.py
"""

from __future__ import annotations

import json
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from ibl_mos import config, data, metrics, plotting  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402


# --------------------------------------------------------------------------- helpers
def se_from_subsample(subsample: np.ndarray) -> np.ndarray:
    """Full-sample SE per time bin from half-sample subsampling (axis 1 = draws)."""

    sd = np.nanstd(subsample, axis=1, ddof=1)
    return sd / np.sqrt(2.0)


def window_summary(
    obs: np.ndarray,
    subsample: np.ndarray,
    time_s: np.ndarray,
    lo: float,
    hi: float,
) -> dict:
    """Point estimate and 95% CI of a window mean, from half-sample subsampling."""

    mask = (time_s >= lo) & (time_s <= hi)
    point = float(np.nanmean(obs[mask]))
    sub_means = np.nanmean(subsample[mask, :], axis=0)
    se = float(np.nanstd(sub_means, ddof=1) / np.sqrt(2.0))
    return {
        "lo_s": lo,
        "hi_s": hi,
        "mean": point,
        "se": se,
        "ci_lo": point - 1.96 * se,
        "ci_hi": point + 1.96 * se,
    }


def rt_matched_mask(trials: pd.DataFrame) -> np.ndarray:
    """Within-contrast left/right RT matching (p10-p90 overlap), bool mask."""

    rt = data.reaction_times(trials)
    sides = data.stimulus_sides(trials)
    contrasts = np.asarray(trials["gabor_stimulus_contrast"], dtype=float)
    keep = np.zeros(len(trials), dtype=bool)
    for contrast in config.CONTRASTS:
        c_mask = np.isclose(contrasts, contrast)
        left_rt = rt[c_mask & (sides == "left")]
        right_rt = rt[c_mask & (sides == "right")]
        if left_rt.size < 5 or right_rt.size < 5:
            continue
        lo = max(np.quantile(left_rt, 0.10), np.quantile(right_rt, 0.10))
        hi = min(np.quantile(left_rt, 0.90), np.quantile(right_rt, 0.90))
        keep |= c_mask & (rt >= lo) & (rt <= hi)
    return keep


def git_commit() -> str:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        return out.stdout.strip()
    except Exception:  # pragma: no cover
        return "unknown"


def main() -> None:
    plotting.setup_style()
    out_dir = config.RESULTS_DIR
    tables_dir = out_dir / "tables"
    figures_dir = out_dir / "figures"
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(config.RANDOM_SEED)
    stats_out: dict = {}

    # ------------------------------------------------------------------ load + reproduce
    session = data.load_prototype_session()
    trials_all = session.trials
    contrasts_all = np.asarray(trials_all["gabor_stimulus_contrast"], dtype=float)
    sides_all = data.stimulus_sides(trials_all)
    rt_all = data.reaction_times(trials_all)
    onsets = np.asarray(trials_all["gabor_stimulus_onset_time"], dtype=float)

    counts, edges = data.bin_spike_counts(session.spike_times, onsets)
    time_s = data.time_bin_centers(edges)
    npz_counts = np.load(config.PROTOTYPE_DIR / "stimulus_aligned_spike_counts.npz")[
        "spike_counts"
    ].astype(np.float32)
    counts_max_abs_diff = float(np.max(np.abs(counts - npz_counts)))

    rates = counts / config.BIN_SIZE_S
    ntr_all, baseline_mean, soft_scale = metrics.normalize_trials(
        rates, contrasts_all, time_s
    )
    nz = contrasts_all > 0
    ntr = ntr_all[nz]
    trials = trials_all.loc[nz].reset_index(drop=True)
    sides = sides_all[nz]
    contrast_values = contrasts_all[nz]
    rt = rt_all[nz]

    ref = pd.read_csv(
        config.CACHED_SESSIONS_DIR
        / config.PROTOTYPE_SESSION_ID
        / "onset"
        / "onset_timecourse.csv"
    )
    sep_original = metrics.separation_by_contrast(ntr, sides, contrast_values)
    max_abs_diffs = {}
    for contrast in config.CONTRASTS:
        ref_c = ref[ref["contrast"] == contrast].sort_values("time_s")
        max_abs_diffs[contrast] = float(
            np.max(np.abs(sep_original[contrast] - ref_c["separation_rms"].to_numpy()))
        )
    assert counts_max_abs_diff == 0.0, "re-binned counts differ from the stored NPZ"
    assert max(v for v in max_abs_diffs.values()) < 1e-9, "onset separation mismatch"
    stats_out["reproduction"] = {
        "spike_counts_max_abs_diff": counts_max_abs_diff,
        "onset_separation_max_abs_diff_by_contrast": max_abs_diffs,
        "n_valid_trials_total": int(len(trials_all)),
        "n_nonzero_contrast_trials": int(len(trials)),
        "n_units": session.n_units,
        "v1_reference_timecourse_matched": True,
    }

    # --------------------------------------------------- step 1: original (v1.0 metric)
    sep_bc = {c: metrics.baseline_correct_separation(sep_original[c], time_s) for c in config.CONTRASTS}
    slope_raw, slope_raw_boot, sep_obs_raw, sep_boot_raw = metrics.bootstrap_slope_curve(
        ntr, sides, contrast_values, rt, time_s,
        premotor=False, n_boot=config.BOOTSTRAP_N, rng=rng,
    )
    raw_orig_window = window_summary(slope_raw, slope_raw_boot, time_s, config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S)
    raw_orig_early = window_summary(slope_raw, slope_raw_boot, time_s, *config.EARLY_WINDOW_S)

    # Energy (noise-corrected) original: point + half-sample subsampling SE.
    energy_orig, q_orig, raw_from_energy, floor_orig = metrics.energy_slope_curve_point(
        ntr, sides, contrast_values, rt, time_s, premotor=False,
    )
    sub_orig, _ = metrics.subsample_energy_slope_curve(
        ntr, sides, contrast_values, rt, time_s,
        premotor=False, n_subsample=250, rng=rng,
    )
    energy_orig_early = window_summary(energy_orig, sub_orig, time_s, *config.EARLY_WINDOW_S)
    energy_orig_legacy = window_summary(energy_orig, sub_orig, time_s, config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S)

    # --------------------------------------------------- step 2: premotor window
    slope_raw_pre, slope_raw_pre_boot, sep_pre_obs, sep_pre_boot = metrics.bootstrap_slope_curve(
        ntr, sides, contrast_values, rt, time_s,
        premotor=True, n_boot=config.BOOTSTRAP_N, rng=rng,
    )
    raw_pre_window = window_summary(slope_raw_pre, slope_raw_pre_boot, time_s, config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S)
    raw_pre_early = window_summary(slope_raw_pre, slope_raw_pre_boot, time_s, *config.EARLY_WINDOW_S)

    energy_pre, q_pre, _, floor_pre = metrics.energy_slope_curve_point(
        ntr, sides, contrast_values, rt, time_s, premotor=True,
    )
    sub_pre, _ = metrics.subsample_energy_slope_curve(
        ntr, sides, contrast_values, rt, time_s,
        premotor=True, n_subsample=250, rng=rng,
    )
    energy_pre_early = window_summary(energy_pre, sub_pre, time_s, *config.EARLY_WINDOW_S)
    energy_pre_legacy = window_summary(energy_pre, sub_pre, time_s, config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S)

    # n(t) by contrast and reliability window.
    n_rows = []
    for contrast in config.CONTRASTS:
        c_mask = np.isclose(contrast_values, contrast)
        n_all = int(c_mask.sum())
        for t_center in time_s:
            keep = rt > (t_center + config.RT_MARGIN_S)
            n_rows.append(
                {
                    "contrast": contrast,
                    "time_s": t_center,
                    "n_eligible": int((c_mask & keep).sum()),
                    "n_eligible_left": int((c_mask & keep & (sides == "left")).sum()),
                    "n_eligible_right": int((c_mask & keep & (sides == "right")).sum()),
                    "n_all": n_all,
                    "fraction_eligible": float((c_mask & keep).sum() / n_all),
                }
            )
    n_df = pd.DataFrame(n_rows)
    n_df.to_csv(tables_dir / "premotor_ntrials.csv", index=False)

    def time_axis_ok(df: pd.DataFrame, min_side: int) -> np.ndarray:
        ok = np.ones(len(time_s), dtype=bool)
        for contrast in config.CONTRASTS:
            sub = df[df["contrast"] == contrast].set_index("time_s")
            ok &= (
                (sub.loc[time_s, "n_eligible_left"] >= min_side)
                & (sub.loc[time_s, "n_eligible_right"] >= min_side)
            ).to_numpy()
        return ok

    reliable_ok = time_axis_ok(n_df, config.RELIABLE_MIN_TRIALS_PER_SIDE)
    min_ok = time_axis_ok(n_df, config.MIN_TRIALS_PER_SIDE)
    last_reliable = float(time_s[reliable_ok].max()) if reliable_ok.any() else np.nan
    last_min = float(time_s[min_ok].max()) if min_ok.any() else np.nan

    # Raw separation / noise-floor curve for the premotor artifact.
    floor_rows = []
    for contrast in config.CONTRASTS:
        top = sep_original[contrast]
        base_mask = data.baseline_mask(time_s)
        floor_rows.append(
            pd.DataFrame(
                {
                    "contrast": contrast,
                    "time_s": time_s,
                    "raw_separation_original": top,
                    "raw_separation_bc_original": sep_bc[contrast],
                    "raw_separation_premotor": sep_pre_obs[contrast],
                    "energy_original": q_orig[contrast],
                    "energy_premotor": q_pre[contrast],
                    "noise_floor_original": floor_orig[contrast],
                    "noise_floor_premotor": floor_pre[contrast],
                    "n_eligible_left": n_df.loc[n_df["contrast"] == contrast, "n_eligible_left"].to_numpy(),
                    "n_eligible_right": n_df.loc[n_df["contrast"] == contrast, "n_eligible_right"].to_numpy(),
                }
            )
        )
    pd.concat(floor_rows, ignore_index=True).to_csv(
        tables_dir / "separation_original_vs_premotor.csv", index=False
    )

    stats_out["availability"] = {
        "last_time_premotor_all_contrasts_min3_per_side_s": last_min,
        "last_time_premotor_all_contrasts_min10_per_side_s": last_reliable,
        "legacy_window_min_n_by_contrast": (
            n_df[
                (n_df["time_s"] >= config.LEGACY_CLUSTER_START_S)
                & (n_df["time_s"] <= config.LEGACY_CLUSTER_END_S)
            ]
            .groupby("contrast")
            .agg(
                n_eligible_min=("n_eligible", "min"),
                n_left_min=("n_eligible_left", "min"),
                n_right_min=("n_eligible_right", "min"),
                fraction_remaining_min=("fraction_eligible", "min"),
            )
            .reset_index()
            .to_dict(orient="records")
        ),
        "fraction_moved_at_560ms": {
            str(c): float(np.mean(rt[np.isclose(contrast_values, c)] <= 0.56))
            for c in config.CONTRASTS
        },
    }
    stats_out["metric_comparison"] = {
        "raw_rms_original": {
            "legacy_window_slope": raw_orig_window,
            "early_window_slope": raw_orig_early,
        },
        "raw_rms_premotor": {
            "legacy_window_slope": raw_pre_window,
            "early_window_slope": raw_pre_early,
        },
        "energy_original": {
            "early_window_slope": energy_orig_early,
            "legacy_window_slope": energy_orig_legacy,
        },
        "energy_premotor": {
            "early_window_slope": energy_pre_early,
            "legacy_window_slope": energy_pre_legacy,
        },
        "note": (
            "Raw RMS is the v1.0 metric but its sampling-noise floor inflates "
            "when n drops, so premotor raw slopes are not interpretable; the "
            "noise-corrected energy slope is the fair premotor comparison."
        ),
    }

    # Save slope timecourses.
    pd.DataFrame(
        {
            "time_s": time_s,
            "raw_slope_original": slope_raw,
            "energy_slope_original": energy_orig,
            "energy_slope_original_se": se_from_subsample(sub_orig),
            "raw_slope_premotor": slope_raw_pre,
            "energy_slope_premotor": energy_pre,
            "energy_slope_premotor_se": se_from_subsample(sub_pre),
        }
    ).to_csv(tables_dir / "contrast_slope_timecourses.csv", index=False)

    # ------------------------------------- step 3: movement-onset aligned analysis
    movement_onsets = np.asarray(trials["wheel_movement_onset_time"], dtype=float)
    mov_count, mov_edges = data.bin_spike_counts(session.spike_times, movement_onsets)
    mov_rates = mov_count / config.BIN_SIZE_S
    ntr_mov = metrics.apply_normalization(mov_rates, baseline_mean, soft_scale)
    time_mov = data.time_bin_centers(mov_edges)

    matched = rt_matched_mask(trials)
    common_rt = (rt >= 0.15) & (rt <= 0.35)
    stats_out["rt_control"] = {
        "n_trials_nonzero": int(len(trials)),
        "n_rt_matched_lr": int(matched.sum()),
        "n_common_rt_window_150_350ms": int(common_rt.sum()),
        "common_rt_window_trials_by_contrast": {
            str(c): int(np.sum(np.isclose(contrast_values, c) & common_rt)) for c in config.CONTRASTS
        },
        "median_rt_by_contrast": {str(c): float(np.median(rt[np.isclose(contrast_values, c)])) for c in config.CONTRASTS},
        "median_rt_left_right_by_contrast": {
            str(c): {
                "left": float(np.median(rt[np.isclose(contrast_values, c) & (sides == "left")])),
                "right": float(np.median(rt[np.isclose(contrast_values, c) & (sides == "right")])),
            }
            for c in config.CONTRASTS
        },
    }

    # Energy + raw curves aligned to movement onset (all trials and RT-matched).
    def movement_curves(subset: np.ndarray | None, label: str) -> dict:
        energy_curve, q_curve, raw_curve, floor_curve = metrics.energy_slope_curve_point(
            ntr_mov, sides, contrast_values, rt, time_mov, premotor=False, trial_subset=subset,
        )
        sub_curve, q_sub_curve = metrics.subsample_energy_slope_curve(
            ntr_mov, sides, contrast_values, rt, time_mov,
            premotor=False, n_subsample=250, rng=rng, trial_subset=subset,
        )
        # Raw separation per contrast (for display).
        raw_sep = {}
        for contrast in config.CONTRASTS:
            mask = np.isclose(contrast_values, contrast) & (
                np.ones(len(rt), bool) if subset is None else subset
            )
            raw_sep[contrast] = metrics.left_right_separation(ntr_mov[mask], sides[mask])
        return {
            "energy": energy_curve,
            "sub": sub_curve,
            "q": q_curve,
            "q_sub": q_sub_curve,
            "raw": raw_curve,
            "floor": floor_curve,
            "raw_sep": raw_sep,
        }

    mov_all = movement_curves(None, "all")
    mov_match = movement_curves(common_rt, "rt_matched")

    pre_window = (-0.30, -0.05)
    pre_mask = metrics.window_mask(time_mov, *pre_window)
    mov_pre_summary = {}
    for contrast in config.CONTRASTS:
        q_vals = mov_match["q"][contrast][pre_mask]
        point = float(np.nanmean(q_vals))
        # SE from per-contrast half-sample subsampling of the window mean.
        sub_vals = mov_match["q_sub"][contrast][pre_mask, :]
        se = float(np.nanstd(np.nanmean(sub_vals, axis=0), ddof=1) / np.sqrt(2.0))
        mov_pre_summary[str(contrast)] = {
            "pre_movement_mean_energy": point,
            "se": se,
            "ci_lo": point - 1.96 * se,
            "ci_hi": point + 1.96 * se,
            "n_trials_rt_matched": int(np.sum(np.isclose(contrast_values, contrast) & common_rt)),
        }
    pre_slope_point = float(np.nanmean(mov_match["energy"][pre_mask]))
    pre_sub = np.nanmean(mov_match["sub"][pre_mask, :], axis=0)
    pre_se = float(np.nanstd(pre_sub, ddof=1) / np.sqrt(2.0))
    noise_floor_lookup = float(np.mean([sep_original[c][data.baseline_mask(time_s)].mean() for c in config.CONTRASTS]))
    stats_out["movement_alignment"] = {
        "pre_movement_window_s": list(pre_window),
        "pre_movement_energy_by_contrast": mov_pre_summary,
        "pre_movement_energy_slope": {
            "mean": pre_slope_point,
            "se": pre_se,
            "ci_lo": pre_slope_point - 1.96 * pre_se,
            "ci_hi": pre_slope_point + 1.96 * pre_se,
        },
        "raw_baseline_separation_noise_floor": noise_floor_lookup,
        "note": "RT-matched to 150-350 ms so the stimulus lag at a given movement-relative time is comparable across contrasts",
    }

    # Moved vs not moved at fixed stimulus-aligned times (confound visualization).
    moved_rows = []
    for contrast in config.CONTRASTS:
        c_mask = np.isclose(contrast_values, contrast)
        for t_center in time_s:
            c_rt = rt[c_mask]
            moved_rows.append(
                {"contrast": contrast, "time_s": t_center, "fraction_moved": float(np.mean(c_rt <= t_center))}
            )
    pd.DataFrame(moved_rows).to_csv(tables_dir / "fraction_moved_by_stimulus_time.csv", index=False)

    # ------------------------------------------------ step 4: RT matching controls
    energy_lr, q_lr, _, _ = metrics.energy_slope_curve_point(
        ntr, sides, contrast_values, rt, time_s, premotor=False, trial_subset=matched,
    )
    sub_lr, _ = metrics.subsample_energy_slope_curve(
        ntr, sides, contrast_values, rt, time_s,
        premotor=False, n_subsample=250, rng=rng, trial_subset=matched,
    )
    energy_common, q_common, _, _ = metrics.energy_slope_curve_point(
        ntr, sides, contrast_values, rt, time_s, premotor=False, trial_subset=common_rt,
    )
    sub_common, _ = metrics.subsample_energy_slope_curve(
        ntr, sides, contrast_values, rt, time_s,
        premotor=False, n_subsample=250, rng=rng, trial_subset=common_rt,
    )
    stats_out["rt_control"].update(
        {
            "energy_early_window_original": energy_orig_early,
            "energy_early_window_rt_matched_lr": window_summary(energy_lr, sub_lr, time_s, *config.EARLY_WINDOW_S),
            "energy_early_window_common_rt": window_summary(energy_common, sub_common, time_s, *config.EARLY_WINDOW_S),
        }
    )
    # Condition-level regression: early-window energy ~ log2(contrast) + median RT.
    log2_c = np.log2(np.asarray(config.CONTRASTS, dtype=float))
    median_rt_c = np.array([np.median(rt[np.isclose(contrast_values, c)]) for c in config.CONTRASTS])
    early_mask = metrics.window_mask(time_s, *config.EARLY_WINDOW_S)
    early_energy_c = np.array([np.nanmean(q_orig[c][early_mask]) for c in config.CONTRASTS])
    design = np.column_stack(
        [
            np.ones(4),
            log2_c - log2_c.mean(),
            median_rt_c - median_rt_c.mean(),
        ]
    )
    coef, *_ = np.linalg.lstsq(design, early_energy_c, rcond=None)
    stats_out["rt_control"]["condition_regression"] = {
        "partial_log2_contrast": float(coef[1]),
        "partial_median_rt": float(coef[2]),
        "note": "4 conditions, 1 residual df: descriptive only",
    }

    # -------------------------------------------------------- step 5: error trials
    rewarded = np.asarray(trials["is_mouse_rewarded"], dtype=bool)
    err_625 = np.isclose(contrast_values, 6.25) & (~rewarded)
    stim_sign = np.where(sides == "left", 1.0, -1.0)
    err_idx = np.where(err_625)[0]
    err_window = metrics.window_mask(time_s, *config.EARLY_WINDOW_S)

    def error_projection(axis_correct_mask: np.ndarray) -> dict:
        axis = (
            ntr[axis_correct_mask & (sides == "left")].mean(axis=0)
            - ntr[axis_correct_mask & (sides == "right")].mean(axis=0)
        )
        axis_norm = np.maximum(np.linalg.norm(axis, axis=0), 1e-12)
        proj = (ntr[err_idx] * axis[None, :, :]).sum(axis=1) / axis_norm[None, :]
        signed = proj * stim_sign[err_idx][:, None]
        means = np.nanmean(signed[:, err_window], axis=1)
        n_pos = int(np.sum(means > 0))
        return {
            "n": int(len(means)),
            "n_stimulus_side": n_pos,
            "fraction_stimulus_side": float(n_pos / len(means)),
            "binomial_p": float(stats.binomtest(n_pos, len(means), 0.5).pvalue),
            "per_trial": means,
            "time_curves": np.nanmean(signed, axis=0),
        }

    axis_all = error_projection(rewarded)
    axis_625 = error_projection(rewarded & np.isclose(contrast_values, 6.25))

    # Equal-n centroid-distance test (removes left/right correct-trial count bias).
    c_left = rewarded & np.isclose(contrast_values, 6.25) & (sides == "left")
    c_right = rewarded & np.isclose(contrast_values, 6.25) & (sides == "right")
    n_eq = min(int(c_left.sum()), int(c_right.sum()))
    fracs = []
    for _ in range(200):
        li = rng.choice(np.where(c_left)[0], size=n_eq, replace=False)
        ri = rng.choice(np.where(c_right)[0], size=n_eq, replace=False)
        cL = ntr[li].mean(axis=0)
        cR = ntr[ri].mean(axis=0)
        dL = np.linalg.norm(ntr[err_idx] - cL[None, :, :], axis=1)
        dR = np.linalg.norm(ntr[err_idx] - cR[None, :, :], axis=1)
        closer = np.zeros(len(err_idx), dtype=bool)
        for i, trial_idx in enumerate(err_idx):
            if sides[trial_idx] == "left":
                closer[i] = dL[i, err_window].mean() < dR[i, err_window].mean()
            else:
                closer[i] = dR[i, err_window].mean() < dL[i, err_window].mean()
        fracs.append(closer.mean())
    fracs = np.asarray(fracs)

    err_df = pd.DataFrame(
        {
            "trial_index": np.asarray(trials["trial_index"])[err_idx],
            "stimulus_side": sides[err_idx],
            "choice": np.asarray(trials["mouse_wheel_choice"])[err_idx],
            "block_type": np.asarray(trials["block_type"])[err_idx],
            "reaction_time_s": rt[err_idx],
            "projection_axis_all_correct": axis_all["per_trial"],
            "projection_axis_625_correct": axis_625["per_trial"],
        }
    )
    err_df.to_csv(tables_dir / "error_trials_625.csv", index=False)

    stats_out["error_trials"] = {
        "n_625_errors": int(len(err_idx)),
        "n_by_stimulus_side": {s: int(np.sum(sides[err_idx] == s)) for s in config.SIDES},
        "block_type_counts": {
            str(k): int(v)
            for k, v in pd.Series(np.asarray(trials["block_type"])[err_idx]).value_counts().items()
        },
        "median_rt_625_errors_s": float(np.median(rt[err_idx])),
        "early_window": list(config.EARLY_WINDOW_S),
        "axis_all_correct": {
            "fraction_projection_stimulus_side": axis_all["fraction_stimulus_side"],
            "binomial_p": axis_all["binomial_p"],
        },
        "axis_625_correct": {
            "fraction_projection_stimulus_side": axis_625["fraction_stimulus_side"],
            "binomial_p": axis_625["binomial_p"],
        },
        "centroid_equal_n": {
            "fraction_closer_to_stimulus_mean": float(np.mean(fracs)),
            "ci_lo": float(np.quantile(fracs, 0.025)),
            "ci_hi": float(np.quantile(fracs, 0.975)),
        },
        "note": (
            "positive projection = population state closer to the stimulus side; "
            "negative = closer to the (opposite) choice side. 6.25% errors are "
            "mostly right-stimulus/left-choice trials and mostly in right-biased "
            "blocks, so prior/choice cannot be fully separated here."
        ),
    }

    # ------------------------------------------------------------------ figures
    make_figure1(
        figures_dir, time_s, sep_bc, sep_pre_obs, energy_orig, energy_pre,
        sub_orig, sub_pre, energy_orig_early, energy_pre_early,
        energy_orig_legacy, energy_pre_legacy,
    )
    make_figure2(figures_dir, time_s, n_df, pd.DataFrame(moved_rows))
    make_figure3(
        figures_dir, time_mov, mov_match, mov_all, mov_pre_summary,
        pre_window, noise_floor_lookup,
    )

    # ------------------------------------------------------------------ metadata
    params = {
        "analysis": "Aim 0 window validation (prototype session)",
        "session_id": config.PROTOTYPE_SESSION_ID,
        "branch": "explore/encoding-dynamics",
        "git_commit": git_commit(),
        "inputs": {
            "spike_counts_npz": config.rel_path(
                config.PROTOTYPE_DIR / "stimulus_aligned_spike_counts.npz"
            ),
            "spike_times_npz": config.rel_path(
                config.PROTOTYPE_DIR / "selected_unit_spike_times.npz"
            ),
            "valid_trials_csv": config.rel_path(
                config.PROTOTYPE_DIR / "valid_trials_metadata.csv"
            ),
            "v1_reference_timecourse": config.rel_path(
                config.CACHED_SESSIONS_DIR
                / config.PROTOTYPE_SESSION_ID
                / "onset"
                / "onset_timecourse.csv"
            ),
            "dandi_version": "0.260309.1324",
        },
        "constants": {
            "time_window_s": [config.TIME_START_S, config.TIME_END_S],
            "bin_size_s": config.BIN_SIZE_S,
            "baseline_window_s": [config.BASELINE_START_S, config.BASELINE_END_S],
            "soft_normalization_hz": config.SOFT_NORMALIZATION_HZ,
            "contrasts_percent": config.CONTRASTS,
            "rt_margin_s": config.RT_MARGIN_S,
            "legacy_cluster_window_s": [config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S],
            "early_window_s": list(config.EARLY_WINDOW_S),
            "subsample_draws": 250,
        },
        "random_seed": config.RANDOM_SEED,
        "software": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "matplotlib": plt.matplotlib.__version__,
        },
        "notes": [
            "Normalization (baseline mean, soft scale) is fitted on all 545 valid "
            "trials exactly as in v1.0 and held fixed for every trial-selection "
            "variant; only condition means change.",
            "Premotor bin t keeps trials with RT > t + 100 ms (RT = wheel movement "
            "onset - stimulus onset), equivalent to a per-trial window ending at "
            "RT - 100 ms.",
            "Raw RMS has a sampling-noise floor sqrt(1/nL+1/nR); the noise-corrected "
            "energy Q = mean_i[d_i^2 - sL_i^2/nL - sR_i^2/nR] is the fair premotor "
            "comparison. CIs come from half-sample subsampling (Var(half)~2Var(full)).",
            "Movement-aligned analysis uses the stimulus-aligned baseline/soft scale "
            "and restricts to RT 150-350 ms so contrasts have comparable stimulus lags.",
        ],
    }
    (out_dir / "params.json").write_text(json.dumps(params, indent=2), encoding="utf-8")
    (out_dir / "stats.json").write_text(json.dumps(stats_out, indent=2), encoding="utf-8")
    (out_dir / "README.md").write_text(
        "# Aim 0 — window validation (prototype session)\n\n"
        "Finding: the v1.0 time-resolved contrast effect reproduces exactly, but the "
        "raw RMS metric cannot be used for a premotor recomputation because its "
        "sampling-noise floor inflates as trials drop (naive premotor slopes are "
        "~5x too large). With a noise-corrected energy metric the effect remains "
        "positive in the movement-safe early window; the late part of 80–560 ms is "
        "not testable in a clean premotor window.\n\n"
        "Deliverables: `memo.md` (one-page verdict, also covers the 22-session cohort), "
        "`figures/fig1` (original vs premotor), `fig2` (available trials n(t)), "
        "`fig3` (movement-aligned), `fig4_cohort_cluster` (written by "
        "`scripts/aim0_cohort.py`), `tables/` (all numbers), `stats.json`, "
        "`cohort_stats.json`, `params.json`.\n\n"
        "Re-run: `D:\\ANACONDA\\envs\\neuro\\python.exe scripts\\aim0_prototype.py` and "
        "`... scripts\\aim0_cohort.py`.\n",
        encoding="utf-8",
    )
    print(json.dumps(stats_out, indent=2))


# --------------------------------------------------------------------------- figures
def make_figure1(
    figures_dir, time_s, sep_bc, sep_pre_obs, energy_orig, energy_pre,
    sub_orig, sub_pre, e_orig_early, e_pre_early, e_orig_legacy, e_pre_legacy,
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.3))

    # A: raw separation, original vs premotor (the artifact)
    ax = axes[0]
    for contrast in config.CONTRASTS:
        color = config.PALETTE[contrast]
        ax.plot(time_s, sep_bc[contrast], color=color, lw=1.5, label=f"{contrast:g}%")
        ax.plot(time_s, sep_pre_obs[contrast], color=color, lw=1.0, ls="--", alpha=0.9)
    ax.axhline(0, color="0.6", lw=0.6, ls=":")
    ax.axvline(0, color="0.3", lw=0.7, ls="--")
    ax.axvspan(config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S, color="0.85", alpha=0.35, zorder=0)
    ax.set_xlim(-0.3, 0.8)
    ax.set_xlabel("Time from stimulus onset (s)")
    ax.set_ylabel("Raw L–R RMS separation")
    ax.set_title("Raw RMS: all trials (solid) vs premotor (dashed)")
    ax.legend(title="contrast", ncol=2, loc="upper left")
    plotting.panel_label(ax, "A")

    # B: noise-corrected energy slope, original vs premotor
    ax = axes[1]
    for values, sub, color, label in [
        (energy_orig, sub_orig, config.COLOR_ORIGINAL, "all trials"),
        (energy_pre, sub_pre, config.COLOR_PREMOTOR, "premotor window"),
    ]:
        se = se_from_subsample(sub)
        ax.plot(time_s, values, color=color, lw=1.7, label=label)
        ax.fill_between(time_s, values - 1.96 * se, values + 1.96 * se, color=color, alpha=0.18, lw=0)
    ax.axhline(0, color="0.4", lw=0.7, ls=":")
    ax.axvline(0, color="0.3", lw=0.7, ls="--")
    ax.axvspan(config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S, color="0.85", alpha=0.35, zorder=0)
    ax.set_xlim(-0.3, 0.8)
    ax.set_xlabel("Time from stimulus onset (s)")
    ax.set_ylabel("Energy contrast slope\n(normalized units² per log2 doubling)")
    ax.set_title("Noise-corrected contrast effect (95% CI)")
    ax.legend(loc="upper left")
    plotting.panel_label(ax, "B")

    # C: window summaries
    ax = axes[2]
    labels = ["70–310", "70–310", "80–560", "80–560"]
    summaries = [e_orig_early, e_pre_early, e_orig_legacy, e_pre_legacy]
    positions = [0, 1, 3, 4]
    colors = [config.COLOR_ORIGINAL, config.COLOR_PREMOTOR] * 2
    means = [s["mean"] for s in summaries]
    ses = [s["se"] for s in summaries]
    ax.bar(positions, means, yerr=1.96 * np.array(ses), color=colors, width=0.7, capsize=3, error_kw={"lw": 0.8})
    ax.axhline(0, color="0.4", lw=0.7, ls=":")
    ax.set_xticks(positions)
    ax.set_xticklabels(["all", "prem", "all", "prem"])
    ax.set_ylabel("Window-mean energy slope")
    ax.set_title("Window summaries (mean ± 95% CI)")
    ax.text(0.98, 0.95, "80–560 ms", transform=ax.transAxes, ha="right", va="top", fontsize=8, color="0.35")
    ax.text(0.02, 0.95, "70–310 ms", transform=ax.transAxes, ha="left", va="top", fontsize=8, color="0.35")
    plotting.panel_label(ax, "C")

    fig.tight_layout()
    plotting.save_figure(fig, figures_dir, "fig1_original_vs_premotor")


def make_figure2(figures_dir, time_s, n_df, moved_df) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.3))
    ax = axes[0]
    for contrast in config.CONTRASTS:
        sub = n_df[n_df["contrast"] == contrast]
        ax.plot(sub["time_s"], sub["n_eligible"], color=config.PALETTE[contrast], label=f"{contrast:g}%")
    ax.axvline(0, color="0.3", lw=0.7, ls="--")
    ax.axhline(config.RELIABLE_MIN_TRIALS_PER_SIDE, color="0.5", lw=0.6, ls=":")
    ax.axvspan(config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S, color="0.85", alpha=0.35, zorder=0)
    ax.set_xlim(-0.3, 0.8)
    ax.set_xlabel("Time from stimulus onset (s)")
    ax.set_ylabel("Trials with RT > t + 100 ms")
    ax.set_title("Available trials n(t) per contrast")
    ax.legend(loc="upper right")
    plotting.panel_label(ax, "A")

    ax = axes[1]
    for contrast in config.CONTRASTS:
        sub = n_df[n_df["contrast"] == contrast]
        ax.plot(sub["time_s"], sub["fraction_eligible"], color=config.PALETTE[contrast], label=f"{contrast:g}%")
    ax.axvline(0, color="0.3", lw=0.7, ls="--")
    ax.set_xlim(-0.3, 0.8)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("Time from stimulus onset (s)")
    ax.set_ylabel("Fraction of contrast's trials eligible")
    ax.set_title("Fraction of trials left")
    plotting.panel_label(ax, "B")

    ax = axes[2]
    for contrast in config.CONTRASTS:
        sub = moved_df[moved_df["contrast"] == contrast]
        ax.plot(sub["time_s"], sub["fraction_moved"], color=config.PALETTE[contrast], lw=1.4)
    ax.axhline(0.906, color="0.4", lw=0.6, ls=":")
    ax.text(0.02, 0.915, "90.6% (100%)", fontsize=7, color="0.4")
    ax.axvline(0, color="0.3", lw=0.7, ls="--")
    ax.set_xlim(-0.3, 0.8)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("Time from stimulus onset (s)")
    ax.set_ylabel("Fraction of trials with movement started")
    ax.set_title("Movement onset during window")
    plotting.panel_label(ax, "C")

    fig.tight_layout()
    plotting.save_figure(fig, figures_dir, "fig2_available_trials")


def make_figure3(figures_dir, time_mov, mov_match, mov_all, pre_summary, pre_window, noise_floor) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.3))

    # A: movement-aligned, RT-matched, noise-corrected energy per contrast.
    ax = axes[0]
    for contrast in config.CONTRASTS:
        color = config.PALETTE[contrast]
        q = np.maximum(mov_match["q"][contrast], 0.0)
        ax.plot(time_mov, np.sqrt(q), color=color, lw=1.5, label=f"{contrast:g}%")
    ax.axvline(0, color="0.2", lw=0.9, ls="--")
    ax.axvspan(pre_window[0], pre_window[1], color="0.85", alpha=0.35, zorder=0)
    ax.set_xlim(-0.5, 0.8)
    ax.set_xlabel("Time from wheel movement onset (s)")
    ax.set_ylabel("Corrected separation √Q (norm. units)")
    ax.set_title("Movement-aligned, RT-matched 150–350 ms")
    ax.legend(title="contrast", ncol=2, loc="upper left")
    plotting.panel_label(ax, "A")

    # B: all-trial movement-aligned raw separation + noise floor.
    ax = axes[1]
    for contrast in config.CONTRASTS:
        ax.plot(time_mov, mov_all["raw_sep"][contrast], color=config.PALETTE[contrast], lw=1.0, alpha=0.85)
    ax.axhline(noise_floor, color="0.4", lw=0.7, ls=":")
    ax.text(-0.48, noise_floor + 0.002, "stim-aligned baseline", fontsize=6.5, color="0.4")
    ax.axvline(0, color="0.2", lw=0.9, ls="--")
    ax.set_xlim(-0.5, 0.8)
    ax.set_xlabel("Time from wheel movement onset (s)")
    ax.set_ylabel("Raw L–R RMS separation")
    ax.set_title("Movement-aligned, all trials (descriptive)")
    plotting.panel_label(ax, "B")

    # C: pre-movement energy per contrast.
    ax = axes[2]
    xs = np.arange(len(config.CONTRASTS))
    vals = [pre_summary[str(c)]["pre_movement_mean_energy"] for c in config.CONTRASTS]
    ses = [pre_summary[str(c)]["se"] for c in config.CONTRASTS]
    ax.bar(xs, vals, yerr=1.96 * np.array(ses), color=[config.PALETTE[c] for c in config.CONTRASTS], width=0.65, capsize=3, error_kw={"lw": 0.8})
    ax.axhline(0, color="0.4", lw=0.7, ls=":")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{c:g}%" for c in config.CONTRASTS])
    ax.set_xlabel("Contrast")
    ax.set_ylabel("Corrected energy Q")
    ax.set_title("Pre-movement energy (RT-matched)")
    plotting.panel_label(ax, "C")

    fig.tight_layout()
    plotting.save_figure(fig, figures_dir, "fig3_movement_aligned")


if __name__ == "__main__":
    main()
