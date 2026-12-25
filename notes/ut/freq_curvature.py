#!/usr/bin/env python3
"""Frequency-curvature mean bias: average of omega(a) vs omega(E[a])."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

dt, K, r = 0.1, 0.05, 0.14
a0, theta0 = 1.0, np.pi / 2
g = a0 + dt * K * np.sin(theta0)
omega = lambda a: np.exp(-1.5 * a)
omega_p = lambda a: -1.5 * omega(a)
omega_pp = lambda a: 2.25 * omega(a)

vSv = r**2 / 2
mean_freq = omega_pp(g) * vSv / 2
sigma = np.sqrt(vSv)

delta = np.linspace(-0.2, 0.2, 400)
residual = omega(g + delta) - omega(g) - omega_p(g) * delta

fig, ax = plt.subplots(figsize=(7, 4))
ax.axvspan(
    -sigma,
    sigma,
    color="C2",
    alpha=0.15,
    label=r"$a$ spread $\sqrt{v_k^{TT}S_kv_k}$",
)
ax.plot(delta, residual, lw=2, color="C2")
ax.axhline(0, color="C0", lw=1, ls="--", label="tangent approximation")
ax.axhline(mean_freq, color="C3", lw=1.3, label="mean frequency shift")
ax.annotate(
    "",
    xy=(0.14, mean_freq),
    xytext=(0.14, 0),
    arrowprops=dict(arrowstyle="->", color="C3", lw=1.5),
)
ax.text(
    0.15,
    mean_freq / 2,
    r"$\dfrac{\omega''(g)}{2}\,v_k^{TT}S_kv_k$",
    color="C3",
    va="center",
    fontsize=9,
)
ax.set_xlabel(r"$\delta a$ around $g=a_{k+1}$")
ax.set_ylabel(r"$\omega(g+\delta a)-\omega(g)-\omega'(g)\delta a$")
ax.set_xlim(-0.22, 0.36)
ax.legend(loc="upper left", fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(Path(__file__).with_name("freq_curvature.svg"))
