# Aim 0 result tables — column guide and provenance

All files are produced by `scripts/aim0_prototype.py` (prototype session) and
`scripts/aim0_cohort.py` (22-session / 18-subject cohort). Do not hand-edit them.
The one-page verdict is in [`../memo.md`](../memo.md); key numbers are also in
`../stats.json` and `../cohort_stats.json`.

## Prototype session (4d8c7767)

| File | Content |
|---|---|
| `separation_original_vs_premotor.csv` | Per contrast × time bin: raw RMS separation (all trials / premotor trials), baseline-corrected versions, noise-corrected energy Q, sampling-noise floor, and premotor trial counts. |
| `contrast_slope_timecourses.csv` | Per time bin: contrast slope of raw RMS and of noise-corrected energy (original and premotor), with subsampling SE. |
| `premotor_ntrials.csv` | Per contrast × time bin: number of trials surviving `RT > t + 100 ms` (total/left/right), and fraction remaining. |
| `fraction_moved_by_stimulus_time.csv` | Per contrast × time bin: fraction of trials whose wheel movement onset is before that stimulus-aligned time. |
| `error_trials_625.csv` | One row per 6.25%-contrast error trial: stimulus side, choice, block type, RT, projection on the stimulus/choice axis (two axis definitions). |

Key definitions: separation = `sqrt(mean_i (L_i - R_i)^2)` over units on
soft-normalised rates; energy = `mean_i[d_i^2 - s_Li^2/n_L - s_Ri^2/n_R]`;
premotor filter = keep trials with `RT > t + 100 ms` (RT = wheel onset − stimulus
onset); movement alignment = spike bins relative to `wheel_movement_onset_time`.

## Cohort (22 sessions / 18 subjects)

| File | Content |
|---|---|
| `cohort_reproduction_validation.csv` | Per session: unit count and max abs difference between this pipeline's onset separation timecourse and the cached v1.0 `onset_timecourse.csv`. |
| `cohort_session_qc.csv` | Per session: units, valid trials, 6.25%-contrast error count, 0%-contrast trials, RT > 2 s truncation counts/fractions. |
| `cohort_cluster_results.csv` | Cluster-based sign-flip permutation results per metric: bin range, edges, cluster mass, permutation p, significant flag. Metrics: `raw_orig`, `q_orig`, `q_pre` (full-coverage only), `q_pre_coverage12`, `raw_pre`, `q_common`. |
| `cohort_window_summaries.csv` | Per metric × window (70–310 ms, 80–560 ms): subject-level mean slope, SEM, number of positive subjects. |
| `cohort_premotor_availability.csv` | Per contrast × time: median number of left/right trials surviving the premotor filter across the 22 sessions. |
| `subject_slopes_{raw_orig,q_orig,q_pre,q_common}.csv` | Subject × time contrast-slope matrices (18 rows, 40 columns: 0–0.8 s, 20 ms bins). |

Notes: `raw_orig` reproduces the v1.0 subject-slope matrix to ~5e-9; `raw_pre`
is reported only to show the raw-RMS noise-floor artifact; `q_*` are the
noise-corrected energy metric; `q_pre_coverage12` is the coverage-tolerant
variant of the premotor cluster test (≥12 subjects per time bin).
