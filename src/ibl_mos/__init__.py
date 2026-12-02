"""Minimal reusable modules for the IBL MOs population-dynamics / encoding project.

Modules
-------
config   -- analysis constants loaded from ``configs/*.yaml`` (v1.0 pipeline values)
data     -- session loading and spike binning
encoding -- ridge-encoding models and variance decomposition (Aim 1)
metrics  -- normalization, separation, slopes, resampling statistics
plotting -- shared figure style
"""

__all__ = ["config", "data", "encoding", "metrics", "plotting"]
