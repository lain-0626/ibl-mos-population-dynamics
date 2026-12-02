"""Shared configuration for the IBL MOs population-dynamics / encoding project.

Dataset identity, paths and analysis constants live in two reviewable YAML files:

    configs/pipeline.yaml   -- DANDI dataset id/version, repository roots, cohort files
    configs/analysis.yaml   -- time windows, binning, contrasts, seeds, figure style

This module loads them and exposes ordinary names (``config.BIN_SIZE_S`` ...),
which is the stable import surface used by ``src/ibl_mos/*``, ``scripts/*`` and
``tests/``. Loading happens once at import time; the values are plain Python
objects from then on.

All analysis constants are the v1.0 pipeline values, so that reproductions of the
published result stay exact. ``tests/test_config_contract.py`` pins every number.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

# ---------------------------------------------------------------- config files
REPO_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = REPO_ROOT / "configs"
PIPELINE_FILE = "pipeline.yaml"
ANALYSIS_FILE = "analysis.yaml"


def _load_yaml(name: str) -> dict[str, Any]:
    """Load a top-level mapping from ``configs/<name>``."""

    path = CONFIG_DIR / name
    if not path.is_file():
        raise FileNotFoundError(
            f"configuration file not found: {path}. "
            "config.py must run from a checkout that contains configs/."
        )
    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, dict):
        raise TypeError(f"{path} must contain a mapping at the top level")
    return data


PIPELINE = _load_yaml(PIPELINE_FILE)
ANALYSIS = _load_yaml(ANALYSIS_FILE)

# ---------------------------------------------------------------- dataset identity
DANDISET_ID = str(PIPELINE["dandiset"]["id"])
DANDISET_VERSION = str(PIPELINE["dandiset"]["version"])

# ---------------------------------------------------------------- paths
# Every path below is derived from REPO_ROOT; no machine-specific absolute path.
PROTOTYPE_SESSION_ID = str(PIPELINE["sessions"]["prototype_mos"])
PROTOTYPE_VISP_SESSION_ID = str(PIPELINE["sessions"]["prototype_visp"])

PROTOTYPE_DIR = (
    REPO_ROOT / PIPELINE["paths"]["prototype_sessions_dir"] / PROTOTYPE_SESSION_ID
)
CACHED_SESSIONS_DIR = REPO_ROOT / PIPELINE["paths"]["cached_sessions_dir"]
CROSS_TABLES_DIR = REPO_ROOT / PIPELINE["paths"]["cross_tables_dir"]
ELIGIBLE_SESSIONS_CSV = CROSS_TABLES_DIR / PIPELINE["paths"]["eligible_sessions_csv"]
# Output directory of the Aim 0 (window validation) analysis.
RESULTS_DIR = REPO_ROOT / PIPELINE["paths"]["analysis_dir"]

# ---------------------------------------------------------------- time axis (v1.0)
TIME_START_S = float(ANALYSIS["time"]["start_s"])
TIME_END_S = float(ANALYSIS["time"]["end_s"])
BIN_SIZE_S = float(ANALYSIS["time"]["bin_size_s"])
SMOOTH_SIGMA_S = float(ANALYSIS["time"]["smooth_sigma_s"])

# ---------------------------------------------------------------- baseline / normalization (v1.0)
BASELINE_START_S = float(ANALYSIS["baseline"]["start_s"])
BASELINE_END_S = float(ANALYSIS["baseline"]["end_s"])
SOFT_NORMALIZATION_HZ = float(ANALYSIS["normalization"]["soft_hz"])

# ---------------------------------------------------------------- stimulus conditions (v1.0)
CONTRASTS = [float(value) for value in ANALYSIS["contrasts_hz"]]
SIDES = [str(side) for side in ANALYSIS["sides"]]

# ---------------------------------------------------------------- trial filtering
# Valid-trial definition (v1.0): required events present and RT inside this window.
RT_MIN_S = float(ANALYSIS["trial_filters"]["rt_min_s"])
RT_MAX_S = float(ANALYSIS["trial_filters"]["rt_max_s"])
RT_MARGIN_S = float(ANALYSIS["trial_filters"]["rt_margin_s"])
MIN_TRIALS_PER_SIDE = int(ANALYSIS["trial_filters"]["min_trials_per_side"])
RELIABLE_MIN_TRIALS_PER_SIDE = int(
    ANALYSIS["trial_filters"]["reliable_min_trials_per_side"]
)

# ---------------------------------------------------------------- statistics (v1.0 / Aim 0)
BOOTSTRAP_N = int(ANALYSIS["statistics"]["bootstrap_n"])
RANDOM_SEED = int(ANALYSIS["statistics"]["random_seed"])
CLUSTER_N_PERMUTATIONS = int(ANALYSIS["statistics"]["cluster_n_permutations"])
CLUSTER_FORMING_ALPHA = float(ANALYSIS["statistics"]["cluster_forming_alpha"])
CLUSTER_ALPHA = float(ANALYSIS["statistics"]["cluster_alpha"])
CLUSTER_RANDOM_SEED = int(ANALYSIS["statistics"]["cluster_random_seed"])

# ---------------------------------------------------------------- analysis windows
LEGACY_CLUSTER_START_S = float(ANALYSIS["windows"]["legacy_cluster_s"][0])
LEGACY_CLUSTER_END_S = float(ANALYSIS["windows"]["legacy_cluster_s"][1])
ONSET_START_S = float(ANALYSIS["windows"]["onset_window_s"][0])
ONSET_END_S = float(ANALYSIS["windows"]["onset_window_s"][1])
# Window that is analytically safe from movement in most trials (analysis aid).
EARLY_WINDOW_S = tuple(
    float(value) for value in ANALYSIS["windows"]["movement_safe_window_s"]
)

# ---------------------------------------------------------------- figure style
FIG_DPI = int(ANALYSIS["figures"]["dpi"])
PALETTE = {
    float(contrast): str(color)
    for contrast, color in ANALYSIS["figures"]["palette"].items()
}
COLOR_LEFT = str(ANALYSIS["figures"]["colors"]["left"])
COLOR_RIGHT = str(ANALYSIS["figures"]["colors"]["right"])
COLOR_ORIGINAL = str(ANALYSIS["figures"]["colors"]["original"])
COLOR_PREMOTOR = str(ANALYSIS["figures"]["colors"]["premotor"])


# ---------------------------------------------------------------- helpers
def rel_path(path: Path | str) -> str:
    """Repo-relative POSIX path for provenance files (no machine-specific paths)."""

    p = Path(path)
    try:
        return p.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return p.as_posix()
