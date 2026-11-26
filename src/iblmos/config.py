"""Shared configuration for Aim 0 (window validation).

All values are the v1.0 pipeline constants, read from
notebooks/06_cross-session_batch_analysis_MOs.ipynb (cells 16/60E) and
README.md, so that the reproduction is exact.
"""

from pathlib import Path

# ---------------------------------------------------------------- paths
REPO_ROOT = Path(__file__).resolve().parents[2]
RESULTS_DIR = REPO_ROOT / "results" / "aim0_motion_confound"
PROTOTYPE_SESSION_ID = "4d8c7767-981c-4347-8e5e-5d5fffe38534"
PROTOTYPE_DIR = REPO_ROOT / "results" / "prototype_sessions" / PROTOTYPE_SESSION_ID
CACHED_SESSIONS_DIR = REPO_ROOT / "results" / "cross_session_MOs" / "session_results"
CROSS_TABLES_DIR = REPO_ROOT / "results" / "cross_session_MOs" / "tables"
ELIGIBLE_SESSIONS_CSV = CROSS_TABLES_DIR / "eligible_mos_sessions.csv"

# ---------------------------------------------------------------- analysis constants (v1.0)
TIME_START_S = -0.5
TIME_END_S = 1.0
BIN_SIZE_S = 0.020
SMOOTH_SIGMA_S = 0.040
BASELINE_START_S = -0.35
BASELINE_END_S = -0.15
SOFT_NORMALIZATION_HZ = 5.0
CONTRASTS = [6.25, 12.5, 25.0, 100.0]
SIDES = ["left", "right"]

# ---------------------------------------------------------------- Aim 0 additions
# Premotor safety margin: keep trials whose wheel movement starts at least
# RT_MARGIN_S after the time bin of interest.
RT_MARGIN_S = 0.100

# Minimum trials per contrast x side to compute a separation value.
MIN_TRIALS_PER_SIDE = 3
# Minimum trials per contrast x side for a separation estimate to be treated as
# reliable (sampling-noise inflation of the raw RMS is severe below this).
RELIABLE_MIN_TRIALS_PER_SIDE = 10

# The v1.0 time-resolved cluster (conservative edges 0.08-0.56 s, bin centers
# 0.07-0.55 s).  We use the bin-center version.
LEGACY_CLUSTER_START_S = 0.07
LEGACY_CLUSTER_END_S = 0.55

# Window that is analytically safe from movement in most trials (analysis aid).
EARLY_WINDOW_S = (0.07, 0.31)

BOOTSTRAP_N = 500
RANDOM_SEED = 20261126

# ---------------------------------------------------------------- cohort statistics (v1.0)
CLUSTER_N_PERMUTATIONS = 5000
CLUSTER_FORMING_ALPHA = 0.05
CLUSTER_ALPHA = 0.05
CLUSTER_RANDOM_SEED = 20260812
ONSET_START_S = 0.0
ONSET_END_S = 0.8

# ---------------------------------------------------------------- helpers
def rel_path(path: Path | str) -> str:
    """Repo-relative POSIX path for provenance files (no machine-specific paths)."""

    p = Path(path)
    try:
        return p.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return p.as_posix()


# ---------------------------------------------------------------- figure style
FIG_DPI = 300
PALETTE = {
    6.25: "#9ecae1",
    12.5: "#4292c6",
    25.0: "#e67e22",
    100.0: "#c0392b",
}
COLOR_LEFT = "#2166ac"
COLOR_RIGHT = "#b2182b"
COLOR_ORIGINAL = "#34495e"
COLOR_PREMOTOR = "#1e8449"
