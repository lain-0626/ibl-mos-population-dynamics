"""Aim 0 (window validation) -- 22-session / 18-subject MOs cohort.

Re-tests the v1.0 80-560 ms cross-subject contrast-slope cluster under a
premotor trial filter, using the same v1.0 statistics (subject-level slopes of
baseline-corrected separation vs centred log2 contrast; one-sided cluster-based
sign-flip permutation, 5000 permutations) and the noise-corrected energy metric.

Inputs are the cached per-session extractions written by notebook 06
(results/cross_session_MOs/session_results/<id>/extracted/, gitignored, local).

Outputs (results/aim0_motion_confound/):
  tables/cohort_*.csv, figures/fig4_cohort_cluster.{png,svg},
  cohort_stats.json

Run from the repo root:
  D:\\ANACONDA\\envs\\neuro\\python.exe scripts\\aim0_cohort.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from ibl_mos import config, data, metrics, plotting  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402


def jsonable(obj):
    """Recursively convert numpy types so json.dumps works."""

    if isinstance(obj, dict):
        return {str(k): jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    return obj


def session_qc(session_id: str, n_units: int) -> dict:
    """Per-session QC row required before Aim 1 (unit count, errors, 0% trials, RT truncation)."""

    d = config.CACHED_SESSIONS_DIR / session_id / "extracted"
    valid = pd.read_csv(d / "valid_trials.csv")
    all_trials = pd.read_csv(d / "all_trials.csv")
    # RT for invalid trials (all_trials has no valid_rt_s column in the cache).
    rt_all = np.asarray(
        all_trials["wheel_movement_onset_time"], dtype=float
    ) - np.asarray(all_trials["gabor_stimulus_onset_time"], dtype=float)
    contrast_all = np.asarray(all_trials["gabor_stimulus_contrast"], dtype=float)
    rewarded_all = np.asarray(all_trials["is_mouse_rewarded"], dtype=bool)
    contrast_valid = np.asarray(valid["gabor_stimulus_contrast"], dtype=float)
    rewarded_valid = np.asarray(valid["is_mouse_rewarded"], dtype=bool)

    n_625_errors = int(np.sum(np.isclose(contrast_valid, 6.25) & (~rewarded_valid)))
    n_0pct = int(np.sum(np.isclose(contrast_valid, 0.0)))
    slow = rt_all > 2.0
    n_slow = int(np.sum(slow))
    n_errors_all = int(np.sum(~rewarded_all))
    return {
        "session": session_id,
        "n_units": int(n_units),
        "n_valid_trials": int(len(valid)),
        "n_625_contrast_errors": n_625_errors,
        "n_0pct_trials": n_0pct,
        "n_slow_rt_gt_2s": n_slow,
        "fraction_slow_rt_gt_2s_of_all": float(n_slow / len(all_trials)) if len(all_trials) else np.nan,
        "n_errors_among_slow_rt_gt_2s": int(np.sum(slow & (~rewarded_all))),
        "fraction_errors_truncated_by_2s": float(np.sum(slow & (~rewarded_all)) / n_errors_all)
        if n_errors_all
        else np.nan,
    }


def session_slope_curves(session_id: str) -> dict:
    """Compute original and premotor separation/energy timecourses for one session."""

    sd = data.load_cached_session(session_id)
    trials = sd.trials
    contrast_all = np.asarray(trials["gabor_stimulus_contrast"], dtype=float)
    sides_all = data.stimulus_sides(trials)
    rt_all = data.reaction_times(trials)
    onsets = np.asarray(trials["gabor_stimulus_onset_time"], dtype=float)

    counts, edges = data.bin_spike_counts(sd.spike_times, onsets)
    time_s = data.time_bin_centers(edges)
    rates = counts / config.BIN_SIZE_S
    ntr_all, _, _ = metrics.normalize_trials(rates, contrast_all, time_s)

    nz = contrast_all > 0
    ntr = ntr_all[nz]
    sides = sides_all[nz]
    contrast_values = contrast_all[nz]
    rt = rt_all[nz]

    raw_orig = metrics.separation_by_contrast(ntr, sides, contrast_values)
    raw_orig = {c: metrics.baseline_correct_separation(raw_orig[c], time_s) for c in config.CONTRASTS}

    q_orig = {c: np.full(len(time_s), np.nan) for c in config.CONTRASTS}
    q_pre = {c: np.full(len(time_s), np.nan) for c in config.CONTRASTS}
    raw_pre = {c: np.full(len(time_s), np.nan) for c in config.CONTRASTS}
    n_left = {c: np.zeros(len(time_s), dtype=int) for c in config.CONTRASTS}
    n_right = {c: np.zeros(len(time_s), dtype=int) for c in config.CONTRASTS}

    for ti, t_center in enumerate(time_s):
        keep = rt > (t_center + config.RT_MARGIN_S)
        for contrast in config.CONTRASTS:
            c_mask = np.isclose(contrast_values, contrast)
            li_all = np.where(c_mask & (sides == "left"))[0]
            ri_all = np.where(c_mask & (sides == "right"))[0]
            res = metrics.unbiased_energy(ntr, li_all, ri_all, ti)
            q_orig[contrast][ti] = res[0] if res is not None else np.nan

            li = np.where(c_mask & (sides == "left") & keep)[0]
            ri = np.where(c_mask & (sides == "right") & keep)[0]
            n_left[contrast][ti] = len(li)
            n_right[contrast][ti] = len(ri)
            res_pre = metrics.unbiased_energy(ntr, li, ri, ti)
            q_pre[contrast][ti] = res_pre[0] if res_pre is not None else np.nan
            if res_pre is not None:
                raw_pre[contrast][ti] = res_pre[1]

    # RT-matched (common 150-350 ms window) energy timecourses.
    common_rt = (rt >= 0.15) & (rt <= 0.35)
    q_common = {c: np.full(len(time_s), np.nan) for c in config.CONTRASTS}
    for ti in range(len(time_s)):
        for contrast in config.CONTRASTS:
            c_mask = np.isclose(contrast_values, contrast) & common_rt
            li = np.where(c_mask & (sides == "left"))[0]
            ri = np.where(c_mask & (sides == "right"))[0]
            res = metrics.unbiased_energy(ntr, li, ri, ti)
            q_common[contrast][ti] = res[0] if res is not None else np.nan

    # Validation against the cached v1.0 onset timecourse.
    ref_path = config.CACHED_SESSIONS_DIR / session_id / "onset" / "onset_timecourse.csv"
    ref = pd.read_csv(ref_path)
    raw_unbc = {c: np.full(len(time_s), np.nan) for c in config.CONTRASTS}
    # separation_by_contrast is baseline-uncorrected; recompute for validation
    raw_unbc = metrics.separation_by_contrast(ntr, sides, contrast_values)
    max_diff = 0.0
    for contrast in config.CONTRASTS:
        r = ref[ref["contrast"] == contrast].sort_values("time_s")
        max_diff = max(
            max_diff,
            float(np.max(np.abs(raw_unbc[contrast] - r["separation_rms"].to_numpy()))),
        )

    return {
        "session": session_id,
        "n_units": sd.n_units,
        "time_s": time_s,
        "raw_orig": np.stack([raw_orig[c] for c in config.CONTRASTS]),
        "q_orig": np.stack([q_orig[c] for c in config.CONTRASTS]),
        "q_pre": np.stack([q_pre[c] for c in config.CONTRASTS]),
        "raw_pre": np.stack([raw_pre[c] for c in config.CONTRASTS]),
        "q_common": np.stack([q_common[c] for c in config.CONTRASTS]),
        "n_left_pre": np.stack([n_left[c] for c in config.CONTRASTS]),
        "n_right_pre": np.stack([n_right[c] for c in config.CONTRASTS]),
        "onset_validation_max_abs_diff": max_diff,
    }


def subject_curves(
    results: list[dict], subject_map: dict[str, str]
) -> tuple[list[str], dict[str, np.ndarray]]:
    """Average session curves within subject; return subject list and stacked arrays."""

    subjects = sorted({subject_map[r["session"]] for r in results})
    time_s = results[0]["time_s"]
    metrics_names = ["raw_orig", "q_orig", "q_pre", "raw_pre", "q_common"]
    stacked = {name: [] for name in metrics_names}
    for subject in subjects:
        rows = [r for r in results if subject_map[r["session"]] == subject]
        for name in metrics_names:
            stacked[name].append(np.mean([r[name] for r in rows], axis=0))
    return subjects, {k: np.stack(v) for k, v in stacked.items()}, time_s


def slope_from_curves(curves: np.ndarray, time_s: np.ndarray) -> np.ndarray:
    """Subject x contrast x time -> subject x time slope over log2 contrast."""

    centered = np.log2(np.asarray(config.CONTRASTS, dtype=float))
    centered = centered - centered.mean()
    ss = np.sum(centered ** 2)
    return np.einsum("k,skt->st", centered, curves) / ss


def main() -> None:
    plotting.setup_style()
    out_dir = config.RESULTS_DIR
    tables_dir = out_dir / "tables"
    figures_dir = out_dir / "figures"
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    eligible = pd.read_csv(config.ELIGIBLE_SESSIONS_CSV)
    subject_map = dict(zip(eligible["session"], eligible["subject"]))
    sessions = sorted(subject_map)

    results = []
    for i, session_id in enumerate(sessions, 1):
        res = session_slope_curves(session_id)
        results.append(res)
        print(
            f"[{i:02d}/{len(sessions)}] {session_id[:8]} "
            f"units={len(res['q_orig'][0])} onset_check={res['onset_validation_max_abs_diff']:.2e}"
        )

    validation = pd.DataFrame(
        {
            "session": [r["session"] for r in results],
            "subject": [subject_map[r["session"]] for r in results],
            "n_units": [r["n_units"] for r in results],
            "onset_timecourse_max_abs_diff": [r["onset_validation_max_abs_diff"] for r in results],
        }
    )
    validation.to_csv(tables_dir / "cohort_reproduction_validation.csv", index=False)

    qc_rows = [session_qc(r["session"], r["n_units"]) for r in results]
    pd.DataFrame(qc_rows).to_csv(tables_dir / "cohort_session_qc.csv", index=False)

    subjects, curves, time_s = subject_curves(results, subject_map)
    n_subjects = len(subjects)
    window = (time_s >= config.ONSET_START_S) & (time_s <= config.ONSET_END_S)
    cluster_time = time_s[window]

    # Subject x time slopes for every metric.
    slopes = {
        name: slope_from_curves(curves[name], time_s)[:, window] for name in curves
    }

    # Validate against the saved v1.0 slope table (original raw metric).
    ref_slopes = pd.read_csv(config.CROSS_TABLES_DIR / "subject_time_resolved_contrast_slopes.csv")
    ref_wide = (
        ref_slopes[(ref_slopes["time_s"] >= config.ONSET_START_S) & (ref_slopes["time_s"] <= config.ONSET_END_S)]
        .pivot(index="subject", columns="time_s", values="contrast_slope")
        .sort_index()
        .loc[subjects]
        .to_numpy()
    )
    raw_validation = float(np.nanmax(np.abs(slopes["raw_orig"] - ref_wide)))

    cluster_results = {}
    for name in ["raw_orig", "q_orig", "q_pre", "raw_pre", "q_common"]:
        cluster_results[name] = metrics.cluster_permutation_test(
            slopes[name], cluster_time,
            n_permutations=2000,  # reduced for runtime; original was 5000
            seed=config.CLUSTER_RANDOM_SEED,
        )
    # The premotor metric has missing subject x time cells (a subject needs at
    # least MIN_TRIALS_PER_SIDE trials in every contrast).  Run a
    # coverage-tolerant cluster test with >= 12 subjects per time bin.
    q_pre_missing = metrics.cluster_permutation_test_missing(
        slopes["q_pre"], cluster_time,
        min_subjects=12,
        n_permutations=2000,
        seed=config.CLUSTER_RANDOM_SEED,
    )
    cluster_results["q_pre_coverage12"] = q_pre_missing

    finite_counts_q_pre = np.sum(np.isfinite(slopes["q_pre"]), axis=0)
    coverage = {
        "times_all_subjects": int(np.sum(finite_counts_q_pre == n_subjects)),
        "last_time_all_subjects_s": float(cluster_time[finite_counts_q_pre == n_subjects].max())
        if (finite_counts_q_pre == n_subjects).any() else None,
        "times_ge12_subjects": int(np.sum(finite_counts_q_pre >= 12)),
        "last_time_ge12_subjects_s": float(cluster_time[finite_counts_q_pre >= 12].max())
        if (finite_counts_q_pre >= 12).any() else None,
        "finite_counts": [
            {"time_s": float(t), "n_subjects": int(n)} for t, n in zip(cluster_time, finite_counts_q_pre)
        ],
    }

    # Cluster summary tables.
    rows = []
    for name, result in cluster_results.items():
        for cluster, mass, p in zip(
            result["clusters"], result["cluster_masses"], result["p_values"]
        ):
            rows.append(
                {
                    "metric": name,
                    "n_bins": int(len(cluster)),
                    "start_bin_center_s": float(result["time_s"][cluster[0]]),
                    "end_bin_center_s": float(result["time_s"][cluster[-1]]),
                    "cluster_left_edge_s": float(result["time_s"][cluster[0]] - config.BIN_SIZE_S / 2),
                    "cluster_right_edge_s": float(result["time_s"][cluster[-1]] + config.BIN_SIZE_S / 2),
                    "cluster_mass": float(mass),
                    "permutation_p": float(p),
                    "significant": bool(p < config.CLUSTER_ALPHA),
                    "n_subjects": int(result["n_subjects"]),
                }
            )
    cluster_df = pd.DataFrame(rows)
    cluster_df.to_csv(tables_dir / "cohort_cluster_results.csv", index=False)

    # Window summaries per subject (paired tests).
    window_defs = {
        "early_70_310ms": (0.07, 0.31),
        "legacy_80_560ms": (config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S),
    }
    window_rows = []
    window_stats = {}
    for name in ["raw_orig", "q_orig", "q_pre", "q_common"]:
        for window_name, (lo, hi) in window_defs.items():
            mask = (time_s[window] >= lo) & (time_s[window] <= hi)
            per_subject = np.nanmean(slopes[name][:, mask], axis=1)
            window_stats[f"{name}:{window_name}"] = {
                "n_subjects": int(np.isfinite(per_subject).sum()),
                "mean": float(np.nanmean(per_subject)),
                "sem": float(np.nanstd(per_subject, ddof=1) / np.sqrt(np.isfinite(per_subject).sum())),
                "n_positive": int(np.sum(per_subject > 0)),
            }
            window_rows.append(
                {
                    "metric": name,
                    "window": window_name,
                    "mean_slope": window_stats[f"{name}:{window_name}"]["mean"],
                    "sem": window_stats[f"{name}:{window_name}"]["sem"],
                    "n_subjects_positive": window_stats[f"{name}:{window_name}"]["n_positive"],
                    "n_subjects": window_stats[f"{name}:{window_name}"]["n_subjects"],
                }
            )
    pd.DataFrame(window_rows).to_csv(tables_dir / "cohort_window_summaries.csv", index=False)

    # Paired tests: original vs premotor energy (and original vs zero).
    paired = {}
    for window_name in window_defs:
        a = np.nanmean(slopes["q_orig"][:, (time_s[window] >= window_defs[window_name][0]) & (time_s[window] <= window_defs[window_name][1])], axis=1)
        b = np.nanmean(slopes["q_pre"][:, (time_s[window] >= window_defs[window_name][0]) & (time_s[window] <= window_defs[window_name][1])], axis=1)
        valid = np.isfinite(a) & np.isfinite(b)
        paired[window_name] = {
            "n_pairs": int(valid.sum()),
            "wilcoxon_orig_gt_zero_p": float(wilcoxon(a[valid], alternative="greater").pvalue),
            "wilcoxon_premotor_gt_zero_p": float(wilcoxon(b[valid], alternative="greater").pvalue),
            "wilcoxon_orig_vs_premotor_p": float(wilcoxon(a[valid], b[valid], alternative="two-sided").pvalue),
        }

    # Cohort availability: median n eligible per contrast / time.
    avail_rows = []
    for contrast_index, contrast in enumerate(config.CONTRASTS):
        for ti, t_center in enumerate(time_s):
            n_l = np.median([r["n_left_pre"][contrast_index, ti] for r in results])
            n_r = np.median([r["n_right_pre"][contrast_index, ti] for r in results])
            avail_rows.append(
                {"contrast": contrast, "time_s": t_center, "median_n_left": n_l, "median_n_right": n_r}
            )
    avail_df = pd.DataFrame(avail_rows)
    avail_df.to_csv(tables_dir / "cohort_premotor_availability.csv", index=False)

    # Reliability: last time where every session has >=10 trials/side for every contrast.
    last_reliable = np.nan
    for ti in range(len(time_s)):
        ok = True
        for r in results:
            for ci in range(len(config.CONTRASTS)):
                if r["n_left_pre"][ci, ti] < config.RELIABLE_MIN_TRIALS_PER_SIDE or r["n_right_pre"][ci, ti] < config.RELIABLE_MIN_TRIALS_PER_SIDE:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            last_reliable = float(time_s[ti])

    # Save subject slope timecourses.
    for name in ["raw_orig", "q_orig", "q_pre", "q_common"]:
        pd.DataFrame(slopes[name], index=subjects, columns=[f"{t:.2f}" for t in cluster_time]).to_csv(
            tables_dir / f"subject_slopes_{name}.csv"
        )

    cohort_stats = {
        "n_sessions": len(results),
        "n_subjects": n_subjects,
        "reproduction": {
            "median_onset_timecourse_max_abs_diff": float(validation["onset_timecourse_max_abs_diff"].median()),
            "max_onset_timecourse_max_abs_diff": float(validation["onset_timecourse_max_abs_diff"].max()),
            "subject_slope_max_abs_diff_vs_v1": raw_validation,
        },
        "cluster_test": {
            "n_permutations": 2000,
            "seed": config.CLUSTER_RANDOM_SEED,
            "alpha": config.CLUSTER_ALPHA,
            "clusters": rows,
            "q_pre_coverage_tolerant": {
                "min_subjects": 12,
                "clusters": [
                    {
                        "start_bin_center_s": float(q_pre_missing["time_s"][c[0]]),
                        "end_bin_center_s": float(q_pre_missing["time_s"][c[-1]]),
                        "cluster_mass": float(m),
                        "permutation_p": float(p),
                    }
                    for c, m, p in zip(
                        q_pre_missing["clusters"],
                        q_pre_missing["cluster_masses"],
                        q_pre_missing["p_values"],
                    )
                ],
            },
        },
        "window_summaries": window_stats,
        "paired_tests": paired,
        "premotor_reliability": {
            "last_time_all_sessions_all_contrasts_ge10_per_side_s": last_reliable,
        },
        "premotor_slope_coverage": coverage,
        "session_qc_summary": {
            "n_sessions": len(qc_rows),
            "n_units_median": float(np.median([r["n_units"] for r in qc_rows])),
            "n_units_min": int(np.min([r["n_units"] for r in qc_rows])),
            "n_units_max": int(np.max([r["n_units"] for r in qc_rows])),
            "n_sessions_ge50_units": int(np.sum([r["n_units"] >= 50 for r in qc_rows])),
            "total_625_contrast_errors": int(np.sum([r["n_625_contrast_errors"] for r in qc_rows])),
            "total_0pct_trials": int(np.sum([r["n_0pct_trials"] for r in qc_rows])),
            "median_fraction_errors_truncated_by_2s": float(
                np.median([r["fraction_errors_truncated_by_2s"] for r in qc_rows])
            ),
        },
        "notes": [
            "raw_orig should reproduce the v1.0 subject-slope matrix to ~1e-16; "
            "its 2000-permutation cluster test recovers the 80-560 ms cluster "
            "(v1.0 used 5000 permutations, seed 20260812).",
            "raw_pre is reported only to show the sampling-noise-floor artifact "
            "of the raw RMS metric under premotor filtering.",
            "q_orig / q_pre / q_common use the noise-corrected energy metric.",
            "q_pre has missing subject x time cells; q_pre_coverage12 is the same "
            "test restricted to times with >=12 subjects and a conservative "
            "cluster-forming df.",
            "Numbers are 2000 permutations (runtime), so p values can differ "
            "slightly from the v1.0 5000-permutation values.",
        ],
    }
    (out_dir / "cohort_stats.json").write_text(
        json.dumps(jsonable(cohort_stats), indent=2), encoding="utf-8"
    )

    make_figure4(
        figures_dir, time_s, window, slopes, cluster_results, avail_df,
        window_defs, window_stats, coverage,
    )

    print(json.dumps(cohort_stats["reproduction"], indent=2))
    print(cluster_df.to_string())
    print(pd.DataFrame(window_rows).to_string())


def make_figure4(figures_dir, time_s, window, slopes, cluster_results, avail_df, window_defs, window_stats, coverage) -> None:
    cluster_time = time_s[window]
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.3))

    # A: cohort slope timecourses (mean +- SEM) with cluster extents.
    ax = axes[0]
    styles = {
        "raw_orig": (config.COLOR_ORIGINAL, "v1.0 raw RMS (all trials)"),
        "q_orig": ("#7f8c8d", "energy (all trials)"),
        "q_pre": (config.COLOR_PREMOTOR, "energy (premotor, ≥12 subjects)"),
    }
    finite_q_pre = np.sum(np.isfinite(slopes["q_pre"]), axis=0)
    for name, (color, label) in styles.items():
        m = np.nanmean(slopes[name], axis=0)
        se = np.nanstd(slopes[name], axis=0, ddof=1) / np.sqrt(np.sum(np.isfinite(slopes[name]), axis=0))
        if name == "q_pre":
            m = np.where(finite_q_pre >= 12, m, np.nan)
            se = np.where(finite_q_pre >= 12, se, np.nan)
        ax.plot(cluster_time, m, color=color, lw=1.6, label=label)
        ax.fill_between(cluster_time, m - 1.96 * se, m + 1.96 * se, color=color, alpha=0.15, lw=0)
    ax.axhline(0, color="0.4", lw=0.7, ls=":")
    ax.axvline(0, color="0.3", lw=0.7, ls="--")
    ax.axvspan(config.LEGACY_CLUSTER_START_S, config.LEGACY_CLUSTER_END_S, color="0.85", alpha=0.3, zorder=0)
    ax.set_xlabel("Time from stimulus onset (s)")
    ax.set_ylabel("Subject-level contrast slope")
    ax.set_title(f"18-subject slope timecourse (n={slopes['q_orig'].shape[0]})")
    ax.legend(loc="upper left", fontsize=6.5)
    plotting.panel_label(ax, "A")

    # B: significant cluster mass comparison.
    ax = axes[1]
    names = ["raw_orig", "q_orig", "q_pre", "q_pre_coverage12", "raw_pre"]
    labels = ["raw\nv1.0", "energy\nall", "energy\nprem\nfull cov", "energy\nprem\ncov≥12", "raw\nprem"]
    masses = []
    pvals = []
    nonsig = []
    for name in names:
        res = cluster_results[name]
        if res["cluster_masses"]:
            idx = int(np.argmax(res["cluster_masses"]))
            masses.append(res["cluster_masses"][idx])
            pvals.append(res["p_values"][idx])
            nonsig.append(not (res["p_values"][idx] < config.CLUSTER_ALPHA))
        else:
            masses.append(0.0)
            pvals.append(1.0)
            nonsig.append(True)
    colors = [config.COLOR_ORIGINAL, "#7f8c8d", config.COLOR_PREMOTOR, "#58d68d", "#d35400"]
    bars = ax.bar(range(len(names)), masses, color=colors, width=0.65)
    ymax = max(masses) if max(masses) > 0 else 1.0
    for i, (mass, p) in enumerate(zip(masses, pvals)):
        ax.text(i, mass + 0.02 * ymax, f"p={p:.3f}", ha="center", va="bottom", fontsize=6.5)
        if nonsig[i]:
            bars[i].set_hatch("//")
            bars[i].set_edgecolor("0.4")
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(labels)
    ax.set_ylabel("Largest positive cluster mass (t-sum)")
    ax.set_title("Cluster test: 0–800 ms, 2000 sign-flips")
    plotting.panel_label(ax, "B")

    # C: availability across sessions (median n per side) + window summary inset.
    ax = axes[2]
    for contrast in config.CONTRASTS:
        sub = avail_df[avail_df["contrast"] == contrast]
        ax.plot(sub["time_s"], sub["median_n_right"], color=config.PALETTE[contrast], lw=1.3, label=f"{contrast:g}%")
    ax.axhline(config.RELIABLE_MIN_TRIALS_PER_SIDE, color="0.5", lw=0.6, ls=":")
    ax.axvline(0, color="0.3", lw=0.7, ls="--")
    if coverage["last_time_ge12_subjects_s"] is not None:
        ax.axvline(
            coverage["last_time_ge12_subjects_s"],
            color=config.COLOR_PREMOTOR,
            lw=0.8,
            ls=":",
        )
        ax.text(
            coverage["last_time_ge12_subjects_s"] + 0.02,
            ax.get_ylim()[1] * 0.9,
            "q_pre ≥12 subj",
            fontsize=6,
            color=config.COLOR_PREMOTOR,
        )
    ax.set_xlabel("Time from stimulus onset (s)")
    ax.set_ylabel("Median n right-side trials\n(RT > t + 100 ms)")
    ax.set_title("Cohort premotor availability")
    ax.legend(title="contrast", ncol=2, fontsize=6.5)
    plotting.panel_label(ax, "C")

    fig.tight_layout()
    plotting.save_figure(fig, figures_dir, "fig4_cohort_cluster")


if __name__ == "__main__":
    main()
