#!/usr/bin/env python3
"""A short kick-drift arc for omega(a) = exp(-3a/2), plus a morphed shape."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

dt, K, arc = 0.1, 0.05, 1.4
a0, theta0 = 1.0, np.pi / 2
omega = lambda a: np.exp(-1.5 * a)

# Nominal trajectory: a short arc in theta.
a, theta = a0, theta0
A, T = [a], [theta]
while theta < theta0 + arc:
    a += dt * K * np.sin(theta)
    theta += dt * omega(a)
    A.append(a)
    T.append(theta)
N = len(A) - 1

# Small initial circle in (theta, a), evolved by the same map.
r = 0.10
phi = np.linspace(0, 2 * np.pi, 200)
shape_a0 = a0 + r * np.cos(phi)
shape_t0 = theta0 + r * np.sin(phi)
shape_a, shape_t = shape_a0.copy(), shape_t0.copy()
for _ in range(N):
    shape_a += dt * K * np.sin(shape_t)
    shape_t += dt * omega(shape_a)

fig, ax = plt.subplots()
ax.plot(T, A, lw=1.5)
ax.plot(shape_t0, shape_a0, lw=1.2)
ax.plot(shape_t, shape_a, lw=1.2)
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")

# Faint vector field (dtheta/dt, da/dt) = (omega(a), K sin(theta)).
ax.autoscale()
xmin, xmax = ax.get_xlim()
ymin, ymax = ax.get_ylim()
ax.set_xlim(xmin - 0.12 * (xmax - xmin), xmax + 0.12 * (xmax - xmin))
ax.set_ylim(ymin - 0.12 * (ymax - ymin), ymax + 0.12 * (ymax - ymin))
xmin, xmax = ax.get_xlim()
ymin, ymax = ax.get_ylim()
TG, AG = np.meshgrid(
    np.linspace(xmin, xmax, 15),
    np.linspace(ymin, ymax, 10),
)
ax.quiver(
    TG,
    AG,
    omega(AG),
    K * np.sin(TG),
    color="0.82",
    alpha=0.8,
    angles="xy",
    scale_units="xy",
    scale=5,
    width=0.0035,
    pivot="mid",
    zorder=0,
)

fig.tight_layout()
fig.savefig(Path(__file__).with_name("trajectory.svg"))
