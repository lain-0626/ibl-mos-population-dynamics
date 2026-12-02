# AGENTS.md — IBL MOs population dynamics / encoding

This file is the working contract for any agent (or human) working in this repository.
Read it before touching code, data, or `results/`. It is not a prompt: it states
non-negotiable rules, the current plan, and where things live.

## 1. Project

This repository analyzes public IBL Brain-Wide Map electrophysiology (DANDI 000409,
version `0.260309.1324`) in mouse secondary motor cortex (MOs). The `main` branch
(tag `v1.0`) documents a descriptive result: visual contrast scales the magnitude and
temporal emergence of stimulus-side-associated population dynamics (positive
contrast-slope cluster roughly 80–560 ms after stimulus onset).

The `explore/encoding-dynamics` branch asks a different, stronger question: how task
variables (evidence, prior, choice, movement) are encoded in single-trial population
trajectories, their geometry, and their dynamics — and how a downstream readout could
consume that information. The current plan is `docs/research-plan.md`, **frozen as
`plan-v0.2` (2026-12-02)**; the long-form background report lives in the project's
Obsidian vault and `docs/research-plan.md` is the canonical, citable version.

## 2. Hard rules

- `data/`, `*.nwb`, and `cache/` are **read-only**. Never modify or delete raw NWB
  files. Derived intermediates that the pipeline reads back go to `data/derived/`
  (tracked inputs) or stay in local caches (git-ignored); `results/` holds only final
  figures and summary tables. New analyses write to a new directory under `results/`.
- Never commit secrets, API keys, `.credentials.yaml`, or tokens. Never paste them into
  notebooks, Markdown, or chat.
- **Do not commit to `main`.** Work on `explore/...`, `analysis/...`, or `paper/...`;
  keep `main` reproducible. `main` moves only by reviewed merge.
- Do not overwrite existing files under `results/` that produced published figures.
  New analyses go to new directories (e.g. `results/aim0_motion_confound/`).
- Do not install heavy dependencies (torch, spikeinterface, LFADS, CEBRA) without
  asking. Light, pinned packages (`statsmodels`, `scikit-learn`, `scipy`) may be added
  to `environment.yml` on a branch first.
- Do not delete or rewrite notebooks in `notebooks/archive/`.
- Do not silently change the analysis plan. Record changes and rationale in a commit
  or a dated note; confirmatory vs exploratory must stay labeled.
- Speed and honesty over pretty results: if a control contradicts the hypothesis, say
  so explicitly and stop building on it until resolved.

## 3. Repo map

```text
ibl-population-dynamics/
├── AGENTS.md              # this file
├── README.md              # v1.0 publication description
├── pyproject.toml         # package metadata (src layout) + test config
├── configs/               # dataset identity, paths, analysis constants (YAML)
├── docs/research-plan.md  # current plan (v0.2 draft → tag plan-v0.2)
├── notebooks/             # pipeline, run from this directory (Path.cwd().parent = repo root)
│   └── archive/           # early exploration, not part of the pipeline
├── src/ibl_mos/           # reusable modules: preprocessing, dynamics, stats, encoding, config, data, metrics, plotting
├── scripts/               # reproducible analyses (aim0_*, aim1_*) + figure assembly (make_figure*)
├── tests/                 # unittest suite pinning the v1.0 numeric contract
├── results/               # final figures and summary tables only
├── data/                  # derived/ = tracked pipeline inputs; raw/ = local, gitignored
└── cache/remfile/         # DANDI read cache (gitignored)
```

- `data/derived/prototype_sessions/<session-id>/` holds the two extracted prototype
  sessions (`4d8c7767…` MOs with 135 units; `e349a2e7…` VISp). These CSVs/NPZs are the
  input for all single-session work; they are tracked so a fresh clone can run `05a`/`05b`.
- `data/derived/cross_session_MOs/session_results/<session-id>/` is a gitignored local
  cache of all 22 eligible MOs sessions (extracted trials + spike times). Prefer reusing
  it over re-downloading; never edit it.
- `data/derived/` also holds `session_inventory.csv`, `global_inventory/` and
  `candidate_sessions/` (see its `README.md` for who writes/reads each file).
- `results/cross_session_MOs/tables/` holds the cross-session summary tables. Treat
  them as the v1.0 reference values when reproducing.

## 4. Data and variables

- DANDI **000409**, version **0.260309.1324**, public; stream via `dandi` + `remfile`;
  cache in `cache/remfile/`. No credentials needed.
- Trials: `gabor_stimulus_contrast` (0/6.25/12.5/25/100), `gabor_stimulus_side`
  (left/right), `mouse_wheel_choice` (clockwise/counter_clockwise),
  `probability_left` (0.2/0.5/0.8), `block_type`, `reaction_time_s`,
  `wheel_movement_onset_time`, `choice_registration_time`, `feedback_time`,
  `is_mouse_rewarded`.
- Valid trials: required events present and reaction time in **0.08–2.0 s**
  (`valid_trials_metadata.csv` for the prototype sessions).
- Units: `ibl_quality_score == 1.0`; spike times aligned to stimulus onset; **20 ms**
  bins; window **−0.5 to 1.0 s**; baseline **−0.35 to −0.15 s**; per-unit normalized
  in the existing analysis.
- Main contrast analysis uses the four non-zero contrasts. **0% contrast trials are not
  bad trials**: they are the prior-only baseline and are required for Aim 1+.
- Error trials are not to be discarded: low-contrast errors and 0% trials are the
  natural experiment for dissociating stimulus, choice, and movement.
- Verify the clockwise/counter_clockwise ↔ left/right mapping per session against
  `is_mouse_rewarded` before using choice. It is verified for `4d8c7767` (clockwise→left,
  100% agreement) but must not be assumed constant across sessions.
- Cohort: 22 eligible MOs sessions / 18 subjects; median 47 units/session; only
  10/22 sessions have ≥50 units. LDS/geometry main analyses are limited to those 10.

## 5. Statistical standards

- Unit of inference is the **subject**, not the session. Average repeated sessions per
  subject or use mixed-effects models. Report subject-level effects with CIs.
- Cross-validate **by trial**, never by time bin (adjacent bins are highly correlated).
  Use split-half estimation for geometry (axes, rotations, subspaces) and evaluate on
  held-out trials. No double dipping.
- Report effect sizes and bootstrap CIs, not only p values. Correct for multiple
  comparisons (cluster-based permutation for time series, FDR otherwise).
- Never select hyperparameters and evaluate on the same data. Nested CV or a held-out
  session set.
- Label analyses as confirmatory vs exploratory. The pre-registered plan is tagged
  `plan-v0.2`; deviations need a dated note.
- Lexicon: write "task-variable encoding", not "sensory encoding", unless the control
  genuinely isolates sensory evidence.

## 6. Output conventions

- Every new results directory contains `README.md` (one-sentence finding) and
  `params.json` (inputs, DANDI version, seeds, package versions, git commit).
- Figures: 300 dpi PNG + SVG; state n (sessions/subjects/trials) in the caption.
- Tables: CSV with a `README.md` describing columns and provenance.
- No absolute paths in new code; resolve paths from the repo root.
- Reproducible analyses should be a script in `scripts/` (or a module in `src/`) that
  can be re-run from the repo root — not a hand-clicked notebook.

## 7. Commands

```powershell
# Python (project environment)
D:\ANACONDA\envs\neuro\python.exe -c "import pynwb, dandi, sklearn, scipy, pandas; print('ok')"

# Run an analysis script from the repo root
cd D:\Ephys_analysis\ibl-population-dynamics
D:\ANACONDA\envs\neuro\python.exe scripts\<script>.py

# Jupyter (must run from notebooks/)
cd D:\Ephys_analysis\ibl-population-dynamics
jupyter lab notebooks
```

## 8. Before you change something

- Read `README.md`, `docs/research-plan.md`, and this file.
- For a new analysis, state: question → data → method → metric → controls → expected
  outcome → how it could fail.
- For a code change, run the smallest relevant check and report what you ran.
- If a result contradicts the current hypothesis, say so explicitly; do not bury it.

## 9. Current focus and priorities (branch `explore/encoding-dynamics`)

| Priority | Task | Type | Gate |
|---|---|---|---|
| **P0-a** | Branch isolation + this AGENTS.md | protective | done when `main` untouched and rules committed |
| **P0-b** | **Aim 0 — window validation** | critical path | done 2026-11-27: verdict B (qualified), see `results/aim0_motion_confound/memo.md` |
| P1 | Aim 1 encoding pilot on 6 sessions (mixed high/low unit counts) | exploratory | pilot done 2026-12-02: joint model beats every single block 6/6 sessions; movement block is RT-only and must be completed with wheel kinematics before cohort expansion |
| P2 | Aim 2/3 geometry & dynamics on the 10 sessions with ≥50 units | deepening | axis stability, model identifiability |
| P3 | Aim 4/5, literature, knowledge base | extension | only after P0/P1 pass |

**Aim 0 execution definition** (details in `docs/research-plan.md` §Aim 0), on prototype
session `4d8c7767…` first, then a small session subset:

1. Reproduce the original result: stimulus-aligned, all valid trials, 20 ms bins, left–right
   RMS separation and contrast-slope timecourse (four non-zero contrasts).
2. **Premotor window**: at each time `t`, keep only trials with `RT > t + 100 ms`; recompute
   separation and contrast slope; also plot available trial count `n(t)` per contrast.
3. **Movement-onset alignment**: align to wheel movement onset and test whether separation
   exists before movement.
4. **RT matching / stratification**: match left/right trials by RT, or include RT as a
   covariate; then re-examine the contrast effect.
5. **Error trials**: on 6.25%-contrast error trials, test whether the population projection is
   closer to the stimulus side or the choice side.

Deliverable: **one-page memo + 3 figures** (original vs premotor; `n(t)`; movement-aligned)
and one explicit verdict:

- **A** — effect robust in the premotor window → proceed to Aim 1 as planned.
- **B** — effect only late/post-movement → rewrite H2/H3, restrict "encoding" to the
  premotor window, or pivot to "movement-related evidence–action coupling".
- **C** — effect essentially disappears → the existing conclusion may be a movement
  artifact; do not build an encoding story on it; redefine the question first.

**P1 boundary (anti-overexpansion)**: Aim 1 pilot is **6 sessions only**, spanning high and
low unit counts. For every session, first record: unit count, 6.25%-contrast error count,
0%-contrast trial count, and fraction of slow errors truncated by the 2 s upper RT bound.

## 10. Current status (update when the branch state changes)

- `2026-11-26`: branch `explore/encoding-dynamics` created from clean `main`; AGENTS.md
  and `docs/research-plan.md` (v0.2 draft) added.
- `2026-11-27`: **Aim 0 (window validation) module complete — verdict B (qualified).**
  Results in `results/aim0_motion_confound/` (memo, 4 figures, tables, stats, per-session
  QC). v1.0 reproduced to machine precision; raw-RMS premotor recompute is invalid due to
  sampling-noise-floor inflation; noise-corrected energy effect survives RT matching but
  the continuous 80–560 ms premotor window is not testable (coverage collapses >0.1 s).
- `2026-12-02`: **`plan-v0.2` frozen** (see `docs/research-plan.md` §4.1). Primary
  confirmatory tests: H1 (axis/gain), H3 (null-space), H4 (readout); H2/H5 exploratory.
  Primary window = movement-safe ≤310 ms; movement-safe metric = noise-corrected energy.
- `2026-12-02`: **Aim 1 pilot module complete** (6 sessions: 135/72/69 units high,
  31/26/20 low; 6 subjects) — `results/aim1_encoding_pilot/`. Trial-wise 5-fold CV with
  nested ridge-alpha selection; joint model beats stimulus-only, choice-only and every
  single block in 6/6 sessions (Wilcoxon p=0.0156); mean joint CV R² = 0.041 in the
  movement-safe window. Caveat: the movement block is an RT-only proxy — wheel kinematics
  are not in the cached trial tables, so this block must be completed before cohort
  expansion or interpretation of the decomposition. Pilot boundary respected (no cohort
  expansion yet).
- `2026-12-02`: branch `refactor/repo-layout` created from `explore/encoding-dynamics`
  for a layout refactor. **P1**: `src/iblmos` → `src/ibl_mos`; analysis constants moved
  to `configs/analysis.yaml` and dataset/path identity to `configs/pipeline.yaml`
  (single source of truth, same import surface); `pyproject.toml` and a `tests/` suite
  added that pin every v1.0 number. **P2a**: final figures moved to
  `results/figures/figure{1..4}/`, figure-assembly scripts moved to `scripts/`, and
  their absolute paths replaced by repo-relative ones. No analysis numbers changed.
- `2026-12-02`: **P2b**: pipeline inputs moved from `results/` to `data/derived/`
  (`session_inventory.csv`, `global_inventory/`, `candidate_sessions/`,
  `prototype_sessions/`); the 172 MB per-session extraction cache moved to
  `data/derived/cross_session_MOs/session_results/` and stays git-ignored. The eight
  pipeline notebooks were edited **only** in their I/O path constants (the absolute
  roots in `04b`/`06` became `Path.cwd().parent`); no analysis logic, parameter or cell
  output changed. `configs/pipeline.yaml` and this contract were updated accordingly.
- `2026-12-02`: **P2b verification** — the pipeline was re-executed in a detached
  worktree at the refactor HEAD, without touching the main checkout. `03` produced three
  byte-identical CSVs; `05a` and `05b` produced byte-identical PNGs for every
  quantitative panel (raster, PSTH, RMS separation, excursion, separation timecourse);
  the two PCA panels of `05b` were 99.94–99.96 % pixel-identical with max channel diff
  2/255 (rasterisation jitter, not a data change); PDFs differ only in creation-date
  metadata. `05a` initially failed with `NameError: name 're' is not defined` — a
  pre-existing missing import, fixed in `660b9fe` (one added import line). `01`, `02`,
  `04a`, `04b` and `06` were not executed (they stream from DANDI); their path
  constants were verified statically.
- `2026-12-02`: **P3**: added `src/ibl_mos/preprocessing.py` (unit/trial QC, reaction
  time), `dynamics.py` (RMS distance, the v1.0 excursion formula, SVD-based PCA, and
  re-exported separation/slope primitives) and `stats.py` (Friedman + Kendall's W,
  subject x condition matrices, log2-contrast slopes, slope summary, percentile
  bootstrap CI). `configs/analysis.yaml` gained `rt_min_s`/`rt_max_s`, exposed as
  `RT_MIN_S`/`RT_MAX_S`. The test suite grew from 18 to 44 tests; new regression tests
  re-derive the published valid-trial set (545 trials) and the published magnitude
  statistics exactly (excursion chi2 = 46.2, W = 0.8556; separation chi2 = 38.4667,
  W = 0.7123). No notebook or result file changed.
- `2026-12-02`: **layout refactor merged into `explore/encoding-dynamics`** via PR #2
  (merge commit `8ab362c`). `main` (`6374138`) and tag `v1.0` (`2ecd3aa`) are untouched.
  `refactor/repo-layout` is fully merged and redundant. Post-merge check: 44 tests pass,
  `src/ibl_mos/` (8 modules), `configs/`, `tests/`, `data/derived/`,
  `results/figures/figure{1..4}/` and `scripts/make_figure*` are in place, and
  `final_project/` is gone.
