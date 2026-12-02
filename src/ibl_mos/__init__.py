"""Minimal reusable modules for the IBL MOs population-dynamics / encoding project.

Modules
-------
config        -- analysis constants loaded from ``configs/*.yaml`` (v1.0 values)
data          -- session loading and spike binning
preprocessing -- trial/unit quality control and the binning entry point
dynamics      -- population separation, excursion and PCA
stats         -- subject-level statistics (Friedman/W, slopes, bootstrap)
encoding      -- ridge-encoding models and variance decomposition (Aim 1)
metrics       -- low-level metrics and resampling machinery
plotting      -- shared figure style
"""

__all__ = [
    "config",
    "data",
    "preprocessing",
    "dynamics",
    "stats",
    "encoding",
    "metrics",
    "plotting",
]
