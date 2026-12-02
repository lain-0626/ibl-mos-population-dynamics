"""Aim 1 pilot (P1): single-trial encoding + variance decomposition on 6 sessions.

Frozen by plan-v0.2:
  * 6 sessions only, spanning high and low unit counts (3 + 3, different subjects)
  * trial-wise 5-fold CV, nested 3-fold CV for ridge alpha
  * design: stimulus side, log2 contrast (+0% indicator), choice, prior, RT, history
  * primary window 0.07-0.31 s (movement-safe); full 0-0.56 s descriptive
  * metrics: CV R^2 per model + leave-one-block-out unique variance
  * per-session QC (units, 6.25%-contrast errors, 0% trials) recorded

Run from the repo root:
  D:\\ANACONDA\\envs\\neuro\\python.exe scripts\\aim1_pilot.py
  D:\\ANACONDA\\envs\\neuro\\python.exe scripts\\aim1_pilot.py --one   # smoke test
"""

from __future__ import annotations

import json
import platform
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from ibl_mos import config, encoding, plotting  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

# 6 pilot sessions: 3 high-unit / 3 low-unit, 6 different subjects.
PILOT_SESSIONS = [
    ("4d8c7767-981c-4347-8e5e-5d5fffe38534", "SWC-038", "high"),
    ("d33baf74-263c-4b37-a0d0-b79dcb80a764", "ZM-2240", "high"),
    ("0f77ca5d-73c2-45bd-aa4c-4c5ed275dbde", "NR-0027", "high"),
    ("d839491f-55d8-4cbe-a298-7839208ba12b", "CSHL049", "low"),
    ("f3ce3197-d534-4618-bf81-b687555d1883", "SWC-043", "low"),
    ("dd4da095-4a99-4bf3-9727-f735077dba66", "ZM-1897", "low"),
]

MODELS = ["M0", "stimulus", "choice", "movement", "prior", "history", "joint"]
BLOCKS = ["stimulus", "choice", "movement", "prior", "history"]
COLORS = {
    "joint": "#2c3e50",
    "stimulus": "#c0392b",
    "choice": "#2e86c1",
    "movement": "#1e8449",
    "prior": "#8e44ad",
    "history": "#e67e22",
    "M0": "#7f8c8d",
}


def git_commit() -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except Exception:
        return "unknown"


def main() -> None:
    plotting.setup_style()
    out_dir = REPO_ROOT / "results" / "aim1_encoding_pilot"
    tables_dir = out_dir / "tables"
    figures_dir = out_dir / "figures"
    tables_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    one_session = "--one" in sys.argv
    sessions = PILOT_SESSIONS[:1] if one_session else PILOT_SESSIONS

    results = []
    for session_id, subject, unit_class in sessions:
        t0 = time.time()
        result = encoding.run_session_encoding(session_id, subject)
        result["unit_class"] = unit_class
        results.append(result)
        print(
            f"[{subject} {session_id[:8]}] units={result['n_units']} "
            f"trials={result['n_trials']} "
            f"joint_R2={result['window_r2']['joint']:.4f} "
            f"({time.time() - t0:.1f}s)"
        )

    if one_session:
        print(json.dumps({k: v for k, v in results[0]["window_r2"].items()}, indent=2))
        return

    time_s = results[0]["time_s"]

    # ------------------------------------------------------------------ tables
    qc = pd.read_csv(
        REPO_ROOT / "results" / "aim0_motion_confound" / "tables" / "cohort_session_qc.csv"
    ).set_index("session")

    session_rows = []
    for r in results:
        q = qc.loc[r["session_id"]]
        session_rows.append(
            {
                "session": r["session_id"],
                "subject": r["subject"],
                "unit_class": r["unit_class"],
                "n_units": r["n_units"],
                "n_trials": r["n_trials"],
                "n_625_contrast_errors": int(q["n_625_contrast_errors"]),
                "n_0pct_trials": int(q["n_0pct_trials"]),
                "choice_mapping_agreement": r["choice_mapping_agreement"],
            }
        )
    sessions_df = pd.DataFrame(session_rows)
    sessions_df.to_csv(tables_dir / "pilot_sessions.csv", index=False)

    r2_rows = []
    for r in results:
        for model in MODELS:
            r2_rows.append(
                {
                    "session": r["session_id"],
                    "subject": r["subject"],
                    "unit_class": r["unit_class"],
                    "n_units": r["n_units"],
                    "model": model,
                    "window": "primary_70_310ms",
                    "r2": r["window_r2"][model],
                }
            )
            r2_rows.append(
                {
                    "session": r["session_id"],
                    "subject": r["subject"],
                    "unit_class": r["unit_class"],
                    "n_units": r["n_units"],
                    "model": model,
                    "window": "full_0_560ms",
                    "r2": r["full_window_r2"][model],
                }
            )
    r2_df = pd.DataFrame(r2_rows)
    r2_df.to_csv(tables_dir / "session_model_r2.csv", index=False)

    var_rows = []
    for r in results:
        for block, value in r["unique_variance"].items():
            var_rows.append(
                {
                    "session": r["session_id"],
                    "subject": r["subject"],
                    "unit_class": r["unit_class"],
                    "n_units": r["n_units"],
                    "block": block,
                    "unique_variance_r2": value,
                }
            )
    var_df = pd.DataFrame(var_rows)
    var_df.to_csv(tables_dir / "variance_decomposition.csv", index=False)

    # Pilot gate statistics (plan-v0.2 Aim 1 go/no-go inputs).
    from scipy.stats import wilcoxon

    primary_rows = r2_df[r2_df["window"] == "primary_70_310ms"]
    model_r2 = primary_rows.pivot_table(
        index="session", columns="model", values="r2"
    )
    gate_tests = {}
    for other_model in ["stimulus", "choice", "movement", "prior", "history"]:
        diff = model_r2["joint"] - model_r2[other_model]
        gate_tests[f"joint_vs_{other_model}"] = {
            "n_sessions_joint_higher": int((diff > 0).sum()),
            "n_sessions": int(len(diff)),
            "wilcoxon_one_sided_p": float(
                wilcoxon(model_r2["joint"], model_r2[other_model], alternative="greater").pvalue
            ),
        }
    best_single = model_r2[["stimulus", "choice", "movement", "prior", "history"]].max(axis=1)
    gate_tests["joint_vs_best_single_block"] = {
        "n_sessions_joint_higher": int((model_r2["joint"] > best_single).sum()),
        "n_sessions": int(len(best_single)),
        "wilcoxon_one_sided_p": float(
            wilcoxon(model_r2["joint"], best_single, alternative="greater").pvalue
        ),
    }
    n_errors = sessions_df["n_625_contrast_errors"].to_numpy()
    gate_tests["error_trial_sufficiency"] = {
        "n_sessions_ge20_low_contrast_errors": int((n_errors >= 20).sum()),
        "n_sessions": int(len(n_errors)),
        "total_625_contrast_errors": int(n_errors.sum()),
        "poolable": bool(n_errors.sum() >= 60),
    }
    pd.DataFrame(
        [
            {"comparison": name, **values}
            for name, values in gate_tests.items()
        ]
    ).to_csv(tables_dir / "pilot_gate.csv", index=False)

    tc_rows = []
    for r in results:
        for model in MODELS:
            for t, value in zip(time_s, r["r2_timecourse"][model]):
                tc_rows.append(
                    {
                        "session": r["session_id"],
                        "subject": r["subject"],
                        "unit_class": r["unit_class"],
                        "model": model,
                        "time_s": float(t),
                        "r2": float(value),
                    }
                )
    pd.DataFrame(tc_rows).to_csv(tables_dir / "r2_timecourses.csv", index=False)

    # ------------------------------------------------------------------ figures
    make_figure_r2_timecourses(figures_dir, time_s, results)
    make_figure_variance(figures_dir, var_df, r2_df)
    make_figure_sessions(figures_dir, sessions_df, r2_df)

    # ------------------------------------------------------------------ metadata
    summary = {
        "n_sessions": len(results),
        "n_high_unit": int(sum(r["unit_class"] == "high" for r in results)),
        "n_low_unit": int(sum(r["unit_class"] == "low" for r in results)),
        "primary_window_s": list(encoding.PRIMARY_WINDOW_S),
        "full_window_s": list(encoding.FULL_WINDOW_S),
        "cv": {
            "outer_folds": encoding.OUTER_FOLDS,
            "inner_folds": encoding.INNER_FOLDS,
            "alpha_grid": list(encoding.ALPHA_GRID),
        },
        "models": MODELS,
        "blocks": BLOCKS,
        "window_r2": {
            model: {
                "mean": float(r2_df[r2_df["model"] == model]["r2"].mean()),
                "sem": float(r2_df[r2_df["model"] == model]["r2"].std(ddof=1) / np.sqrt(len(results))),
            }
            for model in MODELS
        },
        "variance_decomposition": {
            block: {
                "mean": float(var_df[var_df["block"] == block]["unique_variance_r2"].mean()),
                "sem": float(
                    var_df[var_df["block"] == block]["unique_variance_r2"].std(ddof=1)
                    / np.sqrt(len(results))
                ),
                "n_positive": int(
                    (var_df[var_df["block"] == block]["unique_variance_r2"] > 0).sum()
                ),
            }
            for block in BLOCKS
        },
        "sessions": session_rows,
        "gate": gate_tests,
        "go_no_go_note": (
            "Pilot gate (plan-v0.2 Aim 1): joint model must beat stimulus-only and "
            "choice-only in most sessions, and low-contrast error counts must be "
            "sufficient (>=20/session or poolable)."
        ),
    }
    (out_dir / "stats.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    params = {
        "analysis": "Aim 1 pilot: single-trial encoding + variance decomposition (6 sessions)",
        "branch": "explore/encoding-dynamics",
        "git_commit": git_commit(),
        "plan_tag": "plan-v0.2",
        "inputs": {
            "session_cache": "results/cross_session_MOs/session_results/<session>/extracted/",
            "dandi_version": "0.260309.1324",
            "pilot_sessions": [s[0] for s in PILOT_SESSIONS],
        },
        "constants": {
            "outer_folds": encoding.OUTER_FOLDS,
            "inner_folds": encoding.INNER_FOLDS,
            "alpha_grid": list(encoding.ALPHA_GRID),
            "primary_window_s": list(encoding.PRIMARY_WINDOW_S),
            "full_window_s": list(encoding.FULL_WINDOW_S),
            "response_basis": "20 ms firing-rate bins, per-unit z-scored inside training folds",
        },
        "random_seed": encoding.RANDOM_SEED,
        "software": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "matplotlib": plt.matplotlib.__version__,
        },
        "notes": [
            "Pilot boundary: 6 sessions only; no cohort expansion before the gate passes.",
            "Choice sign is verified per session against rewarded trials (must be >=0.9).",
            "Prediction is pooled over units; R^2 is computed on held-out trials.",
        ],
    }
    (out_dir / "params.json").write_text(json.dumps(params, indent=2), encoding="utf-8")
    (out_dir / "README.md").write_text(
        "# Aim 1 encoding pilot (6 sessions, `plan-v0.2`)\n\n"
        "Pilot question: do the frozen task-variable blocks (stimulus, choice, movement, "
        "prior, history) explain single-trial population activity in the movement-safe "
        "window (0.07–0.31 s), and how much unique variance does each block add?\n\n"
        "Design: trial-wise 5-fold CV with nested 3-fold CV for ridge alpha; multi-output "
        "ridge on 20 ms firing-rate bins (per-unit z-scored inside training folds); "
        "variance decomposition via leave-one-block-out CV R² differences. "
        "Sessions: 3 high-unit + 3 low-unit, 6 different subjects (see "
        "`tables/pilot_sessions.csv`).\n\n"
        "Files: `tables/` (session QC, per-model R², variance decomposition, timecourses), "
        "`figures/` (R² timecourses, variance decomposition, per-session summary), "
        "`stats.json`, `params.json`. Re-run: `python scripts/aim1_pilot.py`.\n",
        encoding="utf-8",
    )
    print(json.dumps({k: summary[k] for k in ["window_r2", "variance_decomposition"]}, indent=2))


# --------------------------------------------------------------------------- figures
def make_figure_r2_timecourses(figures_dir, time_s, results) -> None:
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for model in ["stimulus", "choice", "movement", "prior", "history", "joint"]:
        mat = np.stack([r["r2_timecourse"][model] for r in results])
        mean = np.nanmean(mat, axis=0)
        sem = np.nanstd(mat, axis=0, ddof=1) / np.sqrt(mat.shape[0])
        ax.plot(time_s, mean, color=COLORS[model], lw=1.6, label=model)
        ax.fill_between(time_s, mean - sem, mean + sem, color=COLORS[model], alpha=0.15, lw=0)
    ax.axhline(0, color="0.4", lw=0.7, ls=":")
    ax.axvline(0, color="0.3", lw=0.8, ls="--")
    ax.axvspan(*encoding.PRIMARY_WINDOW_S, color="0.85", alpha=0.3, zorder=0)
    ax.set_xlim(-0.3, 0.8)
    ax.set_ylim(bottom=-0.02)
    ax.set_xlabel("Time from stimulus onset (s)")
    ax.set_ylabel("Cross-validated $R^2$ (population response)")
    ax.set_title(f"Aim 1 pilot: CV $R^2$ timecourses (n={len(results)} sessions)")
    ax.legend(ncol=2, fontsize=7)
    fig.tight_layout()
    plotting.save_figure(fig, figures_dir, "fig1_cv_r2_timecourses")


def make_figure_variance(figures_dir, var_df, r2_df) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.3))
    ax = axes[0]
    blocks = var_df["block"].unique()
    means = [var_df[var_df["block"] == b]["unique_variance_r2"].mean() for b in blocks]
    sems = [
        var_df[var_df["block"] == b]["unique_variance_r2"].std(ddof=1) / np.sqrt(len(var_df["session"].unique()))
        for b in blocks
    ]
    colors = [COLORS[b] for b in blocks]
    ax.bar(range(len(blocks)), means, yerr=sems, color=colors, width=0.65, capsize=3, error_kw={"lw": 0.8})
    for i, b in enumerate(blocks):
        vals = var_df[var_df["block"] == b]["unique_variance_r2"].to_numpy()
        ax.scatter(np.full(len(vals), i), vals, s=8, color="0.2", alpha=0.7, zorder=3)
    ax.axhline(0, color="0.4", lw=0.7, ls=":")
    ax.set_xticks(range(len(blocks)))
    ax.set_xticklabels(blocks, rotation=20)
    ax.set_ylabel("Unique variance (ΔCV $R^2$)")
    ax.set_title("Variance decomposition (leave-one-block-out)")
    plotting.panel_label(ax, "A")

    ax = axes[1]
    joint = r2_df[(r2_df["model"] == "joint") & (r2_df["window"] == "primary_70_310ms")]
    stim = r2_df[(r2_df["model"] == "stimulus") & (r2_df["window"] == "primary_70_310ms")]
    xs = np.arange(len(joint))
    ax.bar(xs - 0.18, joint["r2"], width=0.34, color=COLORS["joint"], label="joint")
    ax.bar(xs + 0.18, stim["r2"], width=0.34, color=COLORS["stimulus"], label="stimulus only")
    ax.axhline(0, color="0.4", lw=0.7, ls=":")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{u}\n{s[:8]}" for u, s in zip(joint["n_units"], joint["session"])], fontsize=6)
    ax.set_xlabel("Session (units, id)")
    ax.set_ylabel("CV $R^2$ (0.07–0.31 s)")
    ax.set_title("Joint vs stimulus-only per session")
    ax.legend(fontsize=7)
    plotting.panel_label(ax, "B")
    fig.tight_layout()
    plotting.save_figure(fig, figures_dir, "fig2_variance_decomposition")


def make_figure_sessions(figures_dir, sessions_df, r2_df) -> None:
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    joint = r2_df[(r2_df["model"] == "joint") & (r2_df["window"] == "primary_70_310ms")]
    ax.scatter(joint["n_units"], joint["r2"], s=32, c=["#2c3e50" if c == "high" else "#e67e22" for c in joint["unit_class"]])
    for _, row in joint.iterrows():
        ax.annotate(row["subject"], (row["n_units"], row["r2"]), fontsize=6, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("Units in session")
    ax.set_ylabel("Joint-model CV $R^2$ (0.07–0.31 s)")
    ax.set_title("Encoding quality vs session size")
    fig.tight_layout()
    plotting.save_figure(fig, figures_dir, "fig3_joint_r2_vs_units")


if __name__ == "__main__":
    main()
