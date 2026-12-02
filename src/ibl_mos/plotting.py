"""Plotting helpers for Aim 0 figures."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ibl_mos import config


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.labelsize": 9,
            "axes.titlesize": 9.5,
            "axes.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.7,
            "lines.linewidth": 1.5,
            "legend.fontsize": 7.5,
            "legend.frameon": False,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "savefig.dpi": config.FIG_DPI,
            "figure.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def panel_label(ax, label: str) -> None:
    ax.text(
        -0.16,
        1.04,
        label,
        transform=ax.transAxes,
        fontsize=10,
        fontweight="bold",
        va="bottom",
        ha="left",
    )


def save_figure(fig, directory: Path, stem: str) -> None:
    """Save PNG + SVG with deterministic SVG metadata (clean git diffs on re-run)."""

    directory.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.hashsalt"] = "iblmos"
    fig.savefig(directory / f"{stem}.png", bbox_inches="tight")
    fig.savefig(
        directory / f"{stem}.svg",
        bbox_inches="tight",
        metadata={"Date": None},
    )
    plt.close(fig)
