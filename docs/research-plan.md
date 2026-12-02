# Research plan v0.2 (FROZEN — `plan-v0.2`, 2026-12-02)

Status: **FROZEN**. Tagged `plan-v0.2` after Aim 0 (window validation) concluded with
verdict B (qualified, 2026-11-27). This document is the canonical in-repo summary of the
project's direction report (v0.2, 2026-11-25). If this file and the vault report disagree,
this file wins for analysis decisions. Any change after the freeze requires a dated
deviation note and (for confirmatory analyses) explicit re-tagging.

Owner: project lead. Branch: `explore/encoding-dynamics`.

## 0. One-paragraph version

The v1.0 result — contrast scales the magnitude and temporal emergence of
stimulus-side-associated population dynamics in MOs, with a positive contrast-slope
cluster ~80–560 ms after stimulus — is a robust *descriptive* phenomenon. It cannot
distinguish sensory evidence, decision variables, and movement preparation, because the
task ties stimulus side, choice, and movement direction together and the 80–560 ms
window overlaps movement (at 100% contrast, 90.6% of trials have started moving well
before 560 ms; median RT 191 ms). Aim 0 must first test whether the contrast effect
survives a movement-safe window. If it does, the project moves from "distance between
condition means" to a single-trial generative model: task variables → population
trajectory (geometry + flow field) → readout.

## 1. Hypotheses

- **H1 — Fixed evidence axis, gain modulation.** The left–right separation axis is
  stable across contrast; contrast scales gain $g_c(t)=\lVert\Delta_c(t)\rVert$ and/or
  speed along the axis.
- **H2 — Evidence-to-action rotation.** The population state rotates from an early
  evidence axis to a late action axis; contrast accelerates the rotation. (Under
  rewrite if Aim 0 returns verdict B.)
- **H3 — Hidden representation in the null space.** Part of the evidence representation
  lives in the wheel-movement null subspace; the separation is not fully explained by
  movement.
- **H4 — Fixed readout and threshold.** A fixed linear readout generalizes across
  contrast/prior and its threshold-crossing time predicts RT/choice.
- **H5 (optional) — Prior as initial condition.** Block prior shifts the starting point
  of the trajectory (0% contrast trials, $p_{left}$ 0.2/0.5/0.8).

**Frozen primary tests (confirmatory, `plan-v0.2`): H1, H3, H4.**
Reason: these three jointly test "where information is stored and whether it is readable"
(geometry/gain, hidden null-space representation, readout), and they are robust to the
movement confound quantified in Aim 0. **H2 is frozen as exploratory** (evidence-to-action
rotation; restricted to the movement-safe early window, late rotation reported as
movement-related), and H5 (prior as initial condition) remains exploratory. Lexicon:
"task-variable encoding", not "sensory encoding".

## 2. Work packages

### Aim 0 — Window validation (weeks 0–2) — **completed 2026-11-27, verdict B (qualified)**

Goal: decide whether the v1.0 80–560 ms contrast effect is a movement/choice-time
by-product, and define the analysis window for every later aim.

Inputs (prototype session first): `results/prototype_sessions/4d8c7767-981c-4347-8e5e-5d5fffe38534/`
- `stimulus_aligned_spike_counts.npz` — (545 valid trials × 135 units × 75 bins),
  20 ms bins, −0.5 to 1.0 s.
- `selected_unit_spike_times.npz` — per-unit full-session spike times (for arbitrary
  alignment, e.g. movement onset).
- `valid_trials_metadata.csv` — trial table with contrast, side, choice, reward, RT,
  wheel movement onset, choice registration.

Steps:
1. **Reproduce the original result** — stimulus-aligned, all valid trials, 20 ms bins,
   four non-zero contrasts (6.25/12.5/25/100), left–right RMS separation
   $D(t)=\sqrt{\frac{1}{N}\sum_i (L_i(t)-R_i(t))^2}$ on baseline-centered per-unit
   normalized activity, plus the per-time-bin contrast slope (regress separation on
   $\log_2$ contrast). Match the v1.0 reference values in
   `results/cross_session_MOs/session_results/4d8c7767…/tables/timecourse.csv`.
2. **Premotor window** — at each time $t$ keep only trials with $RT > t + 100$ ms;
   recompute separation and contrast slope; plot available $n(t)$ per contrast.
   (Equivalent per-trial formulation: window = stimulus onset → min(RT−100 ms, 560 ms).)
3. **Movement-onset alignment** — align spikes to `wheel_movement_onset_time`; test
   whether separation exists *before* movement onset (i.e. it is not purely a
   movement-execution signal).
4. **RT matching / stratification** — match left/right trials by RT (or include RT as a
   covariate / stratify by RT quartile), then re-examine the contrast effect. Since
   contrast strongly shortens RT (median 191 ms at 100% vs 758 ms at 6.25%), any
   contrast effect confounded with RT must be shown to survive this.
5. **Error trials** — on 6.25%-contrast error trials (n≈51 in the prototype session;
   n≈10–41 per side), project population activity onto the left–right discriminant axis
   and test whether it is closer to the stimulus side or the choice side.

Outputs: one-page memo + 3 figures (original vs premotor; n(t); movement-aligned) +
tables + params.json under `results/aim0_motion_confound/`.

Verdict:
- **A** — effect robust in the premotor window → proceed to Aim 1 as planned.
- **B** — effect only late/post-movement → rewrite H2/H3; restrict "encoding" to the
  premotor window, or pivot to movement-related evidence–action coupling.
- **C** — effect essentially disappears → v1.0 conclusion may be a movement artifact;
  do not build an encoding story on it; redefine the question first.

Go/no-go: verdict recorded; plan revised accordingly and tagged `plan-v0.2`.

**Aim 0 result (recorded 2026-11-27, verdict B — qualified).** Full memo:
`results/aim0_motion_confound/memo.md`; numbers: `stats.json`, `cohort_stats.json`;
figures: `results/aim0_motion_confound/figures/fig1-4`.

- v1.0 was reproduced to machine precision (22/22 sessions' onset timecourses ≤ 9.7e-17;
  18-subject slope matrix ≤ 4.9e-9; cross-subject raw cluster 0.06–0.56 s, mass
  140.643690 vs 140.643686).
- The v1.0 raw-RMS metric cannot be used for a premotor recomputation: its sampling-noise
  floor inflates when trial numbers drop (prototype naive premotor slope 5.2x larger).
- With a noise-corrected energy metric the effect is real and survives RT matching
  (cluster 0.08–0.54 s at RT 150–350 ms, p=0.0005) and is positive at the subject level in
  the premotor window (14/17 subjects, Wilcoxon p=5.6e-4). However, the continuous
  80–560 ms cluster cannot be reproduced in a clean premotor window because trial coverage
  collapses: full-subject coverage only to 0.05 s, ≥12 subjects to 0.09 s (coverage-tolerant
  cluster after that: one bin, p=0.094). At 100% contrast, 90.6% of trials have moved by
  560 ms and only 6.3% of trials survive in the window.
- Error trials (6.25% contrast, n=51) are inconclusive (stimulus-side projection 56.9%,
  p=0.40; equal-n centroid 46.3%, CI 37–57%); 20.5% of errors are truncated by the 2 s RT
  bound across the cohort.

**Frozen decisions from Aim 0 (`plan-v0.2`):**

1. "Encoding" claims apply to the movement-safe early window **≤ 310 ms** after stimulus
   (baseline −0.35 to −0.15 s). Late dynamics (>~300–400 ms) are reported as
   movement-related evidence–action coupling, not as evidence accumulation.
2. Aim 1 uses the movement-safe window as primary and reports the full 0–560 ms window
   descriptively; both stimulus-aligned and movement-aligned results are shown.
3. The primary metric for movement-safe analyses is the noise-corrected separation energy;
   raw RMS is kept only for v1.0 comparability.
4. Aim 1 error-trial analyses must account for the RT > 2 s truncation selection bias
   (median 20.5% of errors across sessions).

### Aim 1 — Single-trial encoding model and variance decomposition (months 1–3) — **current P1 pilot (starting 2026-12-02)**

Goal: which task variables explain population activity, when, and how much — separating
stimulus side, contrast, choice, movement, prior, history.

Data: 22 eligible MOs sessions (10 with ≥50 units; do not treat the 55 sessions that
merely contain MOs units as independent replicates — 10 of those have 0 units and most
have <20). All valid trials, including 0% contrast and errors.

Methods: design matrix (side, $\log_2$ contrast, choice, prior, RT, wheel
speed/direction, trial history, 0% indicator; spline/basis time expansion) → reduced-rank
ridge / reduced-rank regression → nested-model variance decomposition (stimulus only,
choice only, movement only, joint) with trial-wise cross-validation → dPCA components →
low-dimensional latent states (PCA/factor analysis/GPFA) for Aims 2–3. All windows
follow the Aim 0 definition; report both stimulus-aligned and movement-aligned versions.

Metrics: cross-validated $R^2$; unique variance share per variable; dPCA explained
variance; stimulus/choice subspace angles. Per session record: unit count, 6.25%-contrast
error count, 0%-contrast trial count, fraction of slow errors truncated by the 2 s bound.

Go/no-go: joint model significantly beats stimulus-only and choice-only in most sessions
and low-contrast error counts are sufficient (≥20 per session, or poolable across
sessions) → Aim 2.

**Pilot boundary (anti-overexpansion): 6 sessions only**, spanning high and low unit
counts. No cohort expansion before the pilot gate passes.

### Aim 2 — State geometry: fixed axis or rotation (months 2–5)

Condition means $\mu_{s,c}(t)$; separation axis $u_c(t)$ and gain $g_c(t)$; axis
stability across contrast (cosine/angle, split-half estimation, bootstrap CIs);
cross-contrast decoding; RSA/CKA; early-vs-late rotation angle $\theta(t)$, jPCA;
time-warp vs rotation generative models (identifiability via simulation); choice
stratification; error-trial axis direction. Geometry main analysis only on the 10
sessions with ≥50 units.

Go/no-go: if neither axis stability nor rotation is reliable, fall back to Aim 1
decoding or pooled hierarchical modelling.

### Aim 3 — Dynamics: input gain vs recurrent amplification (months 4–7)

Latent states from Aim 1 (PCA/GPFA, optional LFADS); fit $x_{t+1}=A x_t + B u_t +
\varepsilon_t$; compare M0 static means, M1 input-driven, M2 autonomous, M3 full, M4
switching; leave-trial-out prediction/BIC/parameter stability; interpret $A$
eigenvalues, $B$ gain, $x_0$–prior relation; link neural drift to behavior (DDM).
LDS main analysis limited to the 10 sessions with ≥50 units; $k$ chosen by
participation ratio / split-half reliability (≈3–8), not fixed 5–15. Simulation-based
parameter recovery at 20/47/135 units; 20/40 ms bin sensitivity.

Go/no-go: M3 leave-out advantage stable and the $B$ or $A$ contrast effect repeatable in
≥7/10 sessions → Aim 4; otherwise declare non-identifiability and use model-agnostic
trajectory speed/rotation metrics.

### Aim 4 — Readout and null space (months 6–9)

Potent subspace from wheel kinematics (movement window only) → null complement;
subspace decoding with matched-dimension random-subspace null; temporal generalization
matrices; fixed readout across contrast; single-trial projection threshold-crossing vs
RT; error-trial projection direction. Wheel-kinematic null only — do not claim it covers
eye/whisker/posture movement.

Go/no-go: null-subspace decoding reliably above matched random null and readout predicts
choice/RT → core story; otherwise recenter the paper on movement-related evidence
representation (honest, still publishable).

### Aim 5 (optional) — Cross-area comparison (months 9–12)

Compare MOs geometry/flow with VISp/ALM in the same session; requires re-extraction of
multi-area units. Only after Aims 1–4 are stable.

## 3. Data and feasibility

- Cohort: 22 eligible MOs sessions / 18 subjects; median 47 units (max 135); 10/22
  sessions ≥50 units. Unit quality `ibl_quality_score == 1.0`.
- Raw NWB streamed from DANDI 000409 v0.260309.1324; per-session extracted cache exists
  locally under `results/cross_session_MOs/session_results/` (gitignored).
- Main technical risks: 80–560 ms movement overlap (P0), stimulus/choice/movement
  collinearity (low-contrast errors + 0% trials + choice stratification + RT matching +
  null space), few low-contrast error trials, 20 ms bin coarseness, model
  non-identifiability, double dipping, unit-quality/region bias.

## 4. Statistics and reproducibility

- Inference unit = subject; average repeated sessions or mixed effects.
- Trial-wise cross-validation; split-half geometry; nested CV; no double dipping.
- Permutation tests (condition/trial/session, cluster-based for time series); effect
  sizes with bootstrap CIs; pre-declared primary tests; FDR/cluster correction elsewhere.
- Decouple RT and trajectory speed (time normalization or RT covariate, report both).
- Class imbalance → balanced accuracy/AUC and within-contrast ceilings.
- Normalization sensitivity: raw / sqrt / z-score.
- Every results directory: `README.md` + `params.json` (inputs, DANDI version, seed,
  package versions, git commit). Code in `scripts/` or `src/`, notebooks only orchestrate.
- Plan freeze contents (tag `plan-v0.2`): primary hypotheses/metrics, inclusion criteria,
  CV and hyperparameter rules, statistical models and multiple-comparison strategy,
  sensitivity list, support/falsify criteria.

## 4.1 Freeze record — `plan-v0.2` (2026-12-02)

Frozen at the commit carrying this section; tag `plan-v0.2`. Changes to any of the
following require a dated deviation note (and re-tagging for confirmatory analyses).

| Item | Frozen decision |
|---|---|
| Primary (confirmatory) tests | **H1** (axis stability across contrast + gain scaling), **H3** (null-space representation vs matched-dimension null), **H4** (fixed readout across contrast; threshold-crossing predicts RT/choice) |
| Exploratory | H2 (rotation; movement-safe early window only; late rotation = movement-related), H5 (prior as initial condition) |
| Primary window | Movement-safe stimulus-aligned window **≤ 310 ms** (bin centers 0.07–0.31 s); baseline −0.35 to −0.15 s; 20 ms bins. Full 0–560 ms reported descriptively only. |
| Primary metric | Noise-corrected separation energy `Q = mean_i[d_i² − s_Li²/n_L − s_Ri²/n_R]` for movement-safe analyses; raw RMS for v1.0 comparability only |
| Aim 1 inclusion | 22 eligible MOs sessions / 18 subjects; 10 sessions with ≥50 units for LDS/geometry; unit quality 1.0; valid trials RT 0.08–2.0 s; errors and 0% trials included; per-session QC recorded before analysis |
| Cross-validation | Trial-wise 5-fold (or leave-block-out); hyperparameters selected inside training folds only; no double dipping |
| Statistics | Subject as inference unit; cluster-based sign-flip permutation (5000) for time series; Wilcoxon/Friedman for condition effects; FDR elsewhere; effect sizes with bootstrap CIs |
| Sensitivity list | Raw/sqrt/z-score normalisation; 10/20/40 ms bins; movement-safe window variants (0.07–0.31 vs 0–0.31 s); RT covariate; ≥50-unit session subset |
| Support criteria | H1: cross-contrast axis cosine above permutation null and gain contrast slope > 0 in the movement-safe window. H3: null-subspace decoding above matched random null (95th percentile) in most subjects. H4: readout generalises across contrast (within-contrast chance) and threshold time predicts RT with the correct sign. |
| Falsify criteria | H1: axis orientation indistinguishable from split-half noise or no contrast-dependent gain. H3: null decoding at chance → report movement-related representation only. H4: no cross-contrast generalisation or no threshold–RT relation. |



| Phase | Time | Content | Milestone |
|---|---|---|---|
| P0 | weeks 0–2 | branch, AGENTS.md, Aim 0 window validation | plan tag + Aim 0 memo |
| P1 | months 1–3 | Aim 1 encoding, 6-session pilot → cohort | Fig 2 draft; go/no-go |
| P2 | months 2–5 | Aim 2 geometry | Fig 3; decide main story |
| P3 | months 4–7 | Aim 3 dynamics | Fig 4; identifiability report |
| P4 | months 6–9 | Aim 4 readout/null | Fig 5; core story |
| P5 | months 9–11 | Aim 5 optional, cross-area | extension figure |
| P6 | months 10–12 | figures, stats, writing | submitted draft |

Cadence: biweekly results–decision log; monthly go/no-go review.

## 6. Immediate next actions

- [x] Branch `explore/encoding-dynamics` from clean `main`.
- [x] `AGENTS.md` at repo root.
- [ ] Aim 0: prototype-session recomputation (original vs premotor, movement-aligned,
      RT-matched, error trials) → memo + 3 figures + verdict.
      **Done 2026-11-27 — verdict B (qualified), see the Aim 0 result block above.**
- [ ] Per-session QC table (unit count, 6.25% error count, 0% trial count, 2 s
      truncation fraction) for the 22 eligible sessions.
      **Done — `results/aim0_motion_confound/tables/cohort_session_qc.csv`.**
- [ ] Freeze plan v0.2 (tag) after the Aim 0 verdict. **Done 2026-12-02 — tag `plan-v0.2`.**
- [ ] Aim 1 pilot on 6 sessions (mixed unit counts) with `src/` minimal module
      (trial/unit loader, design matrix, ridge encoding, trial-wise CV) — **in progress.**
