# Aim 1 encoding pilot (6 sessions, `plan-v0.2`)

Pilot question: do the frozen task-variable blocks (stimulus, choice, movement, prior, history) explain single-trial population activity in the movement-safe window (0.07–0.31 s), and how much unique variance does each block add?

Design: trial-wise 5-fold CV with nested 3-fold CV for ridge alpha; multi-output ridge on 20 ms firing-rate bins (per-unit z-scored inside training folds); variance decomposition via leave-one-block-out CV R² differences. Sessions: 3 high-unit + 3 low-unit, 6 different subjects (see `tables/pilot_sessions.csv`).

Files: `tables/` (session QC, per-model R², variance decomposition, timecourses), `figures/` (R² timecourses, variance decomposition, per-session summary), `stats.json`, `params.json`. Re-run: `python scripts/aim1_pilot.py`.
