"""Trial and unit quality control for the IBL MOs analyses.

Extracted from the v1.0 pipeline so that new analyses do not have to re-implement
the QC rules inline:

- units: keep ``ibl_quality_score == 1.0`` (notebooks ``04a``/``04b``/``06``);
- trials: all required event times present and the reaction time inside
  ``[RT_MIN_S, RT_MAX_S]``, with ``reaction_time_s = wheel_movement_onset_time -
  gabor_stimulus_onset_time`` (notebook ``06``, cell 22).

The spike-binning entry point (:func:`bin_spike_counts`) is re-exported from
:mod:`ibl_mos.data`; it is part of the same "raw -> trial x unit x time" step.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ibl_mos import config
from ibl_mos.data import (  # re-exported for a single preprocessing entry point
    baseline_mask,
    bin_spike_counts,
    nonzero_contrast_trials,
    reaction_times,
    stimulus_sides,
    time_bin_centers,
    trial_column,
)

QUALITY_SCORE_COLUMN = "ibl_quality_score"
QUALITY_SCORE_VALUE = 1.0
REACTION_TIME_COLUMN = "reaction_time_s"

# Event times a trial must contain to be usable (AGENTS.md section 4).
REQUIRED_EVENT_COLUMNS = (
    "gabor_stimulus_onset_time",
    "wheel_movement_onset_time",
    "choice_registration_time",
    "feedback_time",
)

__all__ = [
    "QUALITY_SCORE_COLUMN",
    "QUALITY_SCORE_VALUE",
    "REACTION_TIME_COLUMN",
    "REQUIRED_EVENT_COLUMNS",
    "high_quality_units",
    "add_reaction_time",
    "valid_trials",
    "trial_qc_table",
    "bin_spike_counts",
    "time_bin_centers",
    "baseline_mask",
    "nonzero_contrast_trials",
    "trial_column",
    "stimulus_sides",
    "reaction_times",
]


def high_quality_units(
    units: pd.DataFrame,
    *,
    score_column: str = QUALITY_SCORE_COLUMN,
    min_score: float = QUALITY_SCORE_VALUE,
) -> pd.DataFrame:
    """Return the units whose quality score is at least ``min_score``.

    The v1.0 analysis keeps exactly the units scored ``1.0``.
    """

    if score_column not in units.columns:
        raise KeyError(f"unit table has no column {score_column!r}")
    scores = pd.to_numeric(units[score_column], errors="coerce")
    keep = scores >= float(min_score)
    return units.loc[keep].reset_index(drop=True)


def add_reaction_time(
    trials: pd.DataFrame,
    *,
    onset_column: str = "gabor_stimulus_onset_time",
    movement_column: str = "wheel_movement_onset_time",
) -> pd.DataFrame:
    """Return a copy of ``trials`` with a numeric ``reaction_time_s`` column."""

    out = trials.copy()
    out[REACTION_TIME_COLUMN] = pd.to_numeric(
        out[movement_column], errors="coerce"
    ) - pd.to_numeric(out[onset_column], errors="coerce")
    return out


def valid_trials(
    trials: pd.DataFrame,
    *,
    rt_min: float | None = None,
    rt_max: float | None = None,
    required_columns: tuple[str, ...] = REQUIRED_EVENT_COLUMNS,
) -> pd.DataFrame:
    """Return the physically valid trials (v1.0 definition).

    A trial is valid when every column in ``required_columns`` is present and
    non-missing and its reaction time lies inside ``[rt_min, rt_max]`` (both
    inclusive). The returned frame keeps the original columns plus
    ``reaction_time_s``, re-indexed from 0.
    """

    rt_min = config.RT_MIN_S if rt_min is None else float(rt_min)
    rt_max = config.RT_MAX_S if rt_max is None else float(rt_max)

    missing = [column for column in required_columns if column not in trials.columns]
    if missing:
        raise KeyError(f"trial table is missing required event columns: {missing}")

    out = add_reaction_time(trials)
    has_events = out[list(required_columns)].notna().all(axis=1)
    rt_in_range = out[REACTION_TIME_COLUMN].between(rt_min, rt_max, inclusive="both")
    return out.loc[has_events & rt_in_range].reset_index(drop=True)


def trial_qc_table(trials: pd.DataFrame) -> pd.DataFrame:
    """Annotate trials with the QC booleans and the reaction time (no filtering)."""

    out = add_reaction_time(trials)
    missing = [column for column in REQUIRED_EVENT_COLUMNS if column not in out.columns]
    if missing:
        raise KeyError(f"trial table is missing required event columns: {missing}")
    out["has_required_events"] = out[list(REQUIRED_EVENT_COLUMNS)].notna().all(axis=1)
    out["rt_in_range"] = out[REACTION_TIME_COLUMN].between(
        config.RT_MIN_S, config.RT_MAX_S, inclusive="both"
    )
    out["is_valid_trial"] = out["has_required_events"] & out["rt_in_range"]
    return out
