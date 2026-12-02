# `data/derived/` — tracked derived inputs

This directory intentionally sits in Git. It contains the derived tables and
arrays that the pipeline notebooks read back, so that a fresh clone can run the
single-session analyses without streaming and re-extracting the raw NWB files
from DANDI (which takes hours).

## What is tracked

| Path | Written by | Read by |
| --- | --- | --- |
| `session_inventory.csv` | `notebooks/01_session_inventory.ipynb` | `02`, `archive/01b` |
| `global_inventory/*.csv` (4 files) | `notebooks/02_global_session_region_inventory.ipynb` | `03`, `04b`, `06` |
| `candidate_sessions/*.csv` (3 files) | `notebooks/03_select_candidate_sessions.ipynb` | `04a` |
| `prototype_sessions/<session-id>/*` (5 files each) | `notebooks/04a_*`, `04b_*` | `05a`, `05b` |

## What is *not* tracked

- `cross_session_MOs/session_results/` — the 22-session extraction cache
  (~170 MB). Git-ignored; regenerate by re-running `06` (needs DANDI access).
- `raw/` — no raw NWB file is ever stored here; the notebooks stream from
  DANDI (dandiset 000409, version 0.260309.1324) through `remfile`.

## Rules

- These files are **inputs** of the pipeline: do not edit them by hand.
  Regenerate them with the notebook that produced them, and record the change
  in the commit message.
- Provenance of every file is also described in `results/` and in
  `AGENTS.md` §3.
