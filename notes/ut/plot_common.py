#!/usr/bin/env python3
"""Shared plotting helpers for the UT quadratic-term figures."""

import numpy as np

from params import K as DEFAULT_K


def draw_flow(ax, xlim, ylim, K=DEFAULT_K, nx=14, ny=10):
    """Draw the faint phase-space flow (dot θ, dot a) = (ω(a), u(θ))."""
    TG, AG = np.meshgrid(
        np.linspace(xlim[0], xlim[1], nx),
        np.linspace(ylim[0], ylim[1], ny),
    )
    ax.quiver(
        TG,
        AG,
        np.exp(-1.5 * AG),
        K * np.sin(TG),
        color="0.8",
        alpha=0.8,
        angles="xy",
        scale_units="xy",
        scale=10.0,
        width=0.004,
        pivot="mid",
        zorder=0,
    )
