#!/usr/bin/env python3
"""Kick-curvature mean bias: average of sin(theta) vs sin(theta_k)."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

dt, K, r = 0.1, 0.05, 0.14
theta0 = np.pi / 2
S_tt = r**2 / 2
B = dt * K * np.sin(theta0) * S_tt / 2
sigma = np.sqrt(S_tt)

theta = np.linspace(theta0 - 0.28, theta0 + 0.28, 400)
kick = dt * K * (np.sin(theta) - np.sin(theta0))

fig, ax = plt.subplots(figsize=(7, 4))
ax.axvspan(
    theta0 - sigma,
    theta0 + sigma,
    color="C1",
    alpha=0.15,
    label=r"$\theta$ spread $\sqrt{S_{\theta\theta}}$",
)
ax.plot(theta, kick, lw=2, color="C1")
ax.axhline(0, color="C0", lw=1, ls="--", label="nominal kick")
ax.axhline(-B, color="C2", lw=1.3, label=r"mean kick shift")
ax.annotate(
    "",
    xy=(theta0 + 0.19, -B),
    xytext=(theta0 + 0.19, 0),
    arrowprops=dict(arrowstyle="->", color="C2", lw=1.5),
)
ax.text(
    theta0 + 0.20,
    -B / 2,
    r"$-\dfrac{K\Delta t}{2}\sin\theta_k\,S_{\theta\theta}$",
    color="C2",
    va="center",
    fontsize=9,
)
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"kick change in $a$")
ax.set_xlim(theta0 - 0.3, theta0 + 0.55)
ax.legend(loc="lower left", fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(Path(__file__).with_name("kick_curvature.svg"))
