"""Data loading and spike binning for Aim 0.

Two access paths:
  * load_prototype_session(): the pre-extracted prototype-session NPZ/CSVs
    (results/prototype_sessions/<id>/).
  * load_cached_session(): the gitignored per-session extraction cache written
    by notebook 06 (results/cross_session_MOs/session_results/<id>/extracted/).

Spike binning is vectorised per unit with np.searchsorted + np.add.at, which is
fast enough to bin all cached sessions.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from ibl_mos import config


@dataclass
class SpikeData:
    """Container for one session's trials, units and spike times."""

    trials: pd.DataFrame          # valid trials only, original row order
    spike_times: list[np.ndarray] # one sorted spike-time array (s) per unit
    unit_indices: np.ndarray      # cluster ids, same order as spike_times

    @property
    def n_units(self) -> int:
        return len(self.spike_times)


def load_prototype_session() -> SpikeData:
    """Load the MOs prototype session from the tracked extraction."""

    d = config.PROTOTYPE_DIR
    trials = pd.read_csv(d / "valid_trials_metadata.csv")
    z = np.load(d / "selected_unit_spike_times.npz", allow_pickle=True)
    unit_indices = np.asarray(z["unit_index"])
    spike_times = [np.asarray(t, dtype=float) for t in z["spike_times"]]
    return SpikeData(trials=trials, spike_times=spike_times, unit_indices=unit_indices)


def load_cached_session(session_id: str) -> SpikeData:
    """Load one of the 22 cached MOs sessions (notebook-06 extraction)."""

    d = config.CACHED_SESSIONS_DIR / session_id / "extracted"
    trials = pd.read_csv(d / "valid_trials.csv")
    units = pd.read_csv(d / "selected_units.csv")
    z = np.load(d / "selected_unit_spike_times.npz", allow_pickle=True)
    unit_indices = np.asarray(z["unit_indices"])
    spike_times = [
        np.asarray(z[f"spikes_{i:04d}"], dtype=float) for i in range(len(unit_indices))
    ]
    # The cache stores spike arrays by position; units.csv is the metadata table.
    assert len(spike_times) == len(units)
    return SpikeData(trials=trials, spike_times=spike_times, unit_indices=unit_indices)


def bin_spike_counts(
    spike_times: list[np.ndarray],
    onsets: np.ndarray,
    time_start: float = config.TIME_START_S,
    time_end: float = config.TIME_END_S,
    bin_size: float = config.BIN_SIZE_S,
) -> tuple[np.ndarray, np.ndarray]:
    """Bin spikes into trial x unit x time counts.

    Parameters
    ----------
    spike_times : list of (n_spikes,) sorted spike-time arrays, one per unit.
    onsets : (n_trials,) alignment times (e.g. stimulus onset) in seconds.

    Returns
    -------
    counts : (n_trials, n_units, n_bins) float32
    edges : (n_bins + 1,) bin edges relative to the alignment event.
    """

    n_trials = len(onsets)
    n_bins = int(round((time_end - time_start) / bin_size))
    edges = np.linspace(time_start, time_end, n_bins + 1)
    counts = np.zeros((n_trials, len(spike_times), n_bins), dtype=np.float32)

    # Replicate np.histogram(spike_times, bins=onset + edges) exactly, including
    # its boundary convention (left edges inclusive, final right edge included),
    # but pre-slice each unit's spikes to the trial window first for speed.
    for ti, onset in enumerate(onsets):
        trial_edges = onset + edges
        first_edge, last_edge = trial_edges[0], trial_edges[-1]
        for ui, spikes in enumerate(spike_times):
            if spikes.size == 0:
                continue
            lo = np.searchsorted(spikes, first_edge, side="left")
            hi = np.searchsorted(spikes, last_edge, side="right")
            if hi <= lo:
                continue
            seg = spikes[lo:hi]
            bin_idx = np.searchsorted(trial_edges, seg, side="right") - 1
            bin_idx = np.clip(bin_idx, 0, n_bins - 1)
            counts[ti, ui] = np.bincount(bin_idx, minlength=n_bins)[:n_bins]

    return counts, edges


def time_bin_centers(edges: np.ndarray) -> np.ndarray:
    return (edges[:-1] + edges[1:]) / 2.0


def baseline_mask(time_centers: np.ndarray) -> np.ndarray:
    return (time_centers >= config.BASELINE_START_S) & (
        time_centers < config.BASELINE_END_S
    )


def nonzero_contrast_trials(trials: pd.DataFrame) -> pd.DataFrame:
    """Valid trials at the four non-zero contrasts (main analysis set)."""

    keep = trials["gabor_stimulus_contrast"].isin(config.CONTRASTS)
    return trials.loc[keep].reset_index(drop=True)


def trial_column(trials: pd.DataFrame, name: str) -> np.ndarray:
    if name not in trials.columns:
        raise KeyError(f"trial table has no column {name!r}")
    return np.asarray(trials[name])


def stimulus_sides(trials: pd.DataFrame) -> np.ndarray:
    return (
        trials["gabor_stimulus_side"]
        .astype(str)
        .str.strip()
        .str.lower()
        .to_numpy()
    )


def reaction_times(trials: pd.DataFrame) -> np.ndarray:
    """Reaction time (s), with fallback to wheel onset - stimulus onset."""

    if "reaction_time_s" in trials.columns:
        return np.asarray(trials["reaction_time_s"], dtype=float)
    return (
        np.asarray(trials["wheel_movement_onset_time"], dtype=float)
        - np.asarray(trials["gabor_stimulus_onset_time"], dtype=float)
    )
