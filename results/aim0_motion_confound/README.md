# Aim 0 — window validation (prototype session)

Finding: the v1.0 time-resolved contrast effect reproduces exactly, but the raw RMS metric cannot be used for a premotor recomputation because its sampling-noise floor inflates as trials drop (naive premotor slopes are ~5x too large). With a noise-corrected energy metric the effect remains positive in the movement-safe early window; the late part of 80–560 ms is not testable in a clean premotor window.

Deliverables: `memo.md` (one-page verdict, also covers the 22-session cohort), `figures/fig1` (original vs premotor), `fig2` (available trials n(t)), `fig3` (movement-aligned), `fig4_cohort_cluster` (written by `scripts/aim0_cohort.py`), `tables/` (all numbers), `stats.json`, `cohort_stats.json`, `params.json`.

Re-run: `D:\ANACONDA\envs\neuro\python.exe scripts\aim0_prototype.py` and `... scripts\aim0_cohort.py`.
