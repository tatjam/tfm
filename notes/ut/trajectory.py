#!/usr/bin/env python3
"""A short kick-drift arc for omega(a) = exp(-3a/2), plus a morphed shape."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

dt, K, arc = 0.1, 0.05, 2.0
a0, theta0 = 1.0, np.pi / 2
omega = lambda a: np.exp(-1.5 * a)

# Nominal trajectory and accumulated Jacobian: a short arc in theta.
a, theta = a0, theta0
A, T = [a], [theta]
Jlist = [np.eye(2)]
Jtot = np.eye(2)
while theta < theta0 + arc:
    a_next = a + dt * K * np.sin(theta)
    omega_g = omega(a_next)
    omega_p = -1.5 * omega_g
    Jstep = np.array(
        [
            [1.0, dt * K * np.cos(theta)],
            [dt * omega_p, 1.0 + dt * omega_p * dt * K * np.cos(theta)],
        ]
    )
    Jtot = Jstep @ Jtot
    Jlist.append(Jtot)
    a, theta = a_next, theta + dt * omega_g
    A.append(a)
    T.append(theta)
N = len(A) - 1
snapshots = sorted({N // 4, N // 2, 3 * N // 4, N})

# Small initial circle in (theta, a), evolved by the same map.
r = 0.14
phi = np.linspace(0, 2 * np.pi, 260)
shape_a0 = a0 + r * np.cos(phi)
shape_t0 = theta0 + r * np.sin(phi)
da0, dt0 = shape_a0 - a0, shape_t0 - theta0

shapes = {}
shape_a, shape_t = shape_a0.copy(), shape_t0.copy()
for k in range(1, N + 1):
    shape_a += dt * K * np.sin(shape_t)
    shape_t += dt * omega(shape_a)
    if k in snapshots:
        shapes[k] = (shape_a.copy(), shape_t.copy())

fig, ax = plt.subplots(figsize=(9, 3))
ax.plot(T, A, lw=1.5, color="C0")
ax.plot(shape_t0, shape_a0, lw=1.2, color="C1")
for k in snapshots:
    sa, st = shapes[k]
    Jk = Jlist[k]
    lin_a = A[k] + Jk[0, 0] * da0 + Jk[0, 1] * dt0
    lin_t = T[k] + Jk[1, 0] * da0 + Jk[1, 1] * dt0
    alpha = 1.0 if k == N else 0.45
    ax.plot(st, sa, lw=1.2, color="C2", alpha=alpha)
    ax.plot(lin_t, lin_a, lw=1.2, ls="--", color="C3", alpha=alpha)
    ax.plot([T[k]], [A[k]], marker=".", ms=4, color="C0")

ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")
ax.set_aspect("equal")

# Faint vector field (dtheta/dt, da/dt) = (omega(a), K sin(theta)).
ax.autoscale()
xmin, xmax = ax.get_xlim()
ymin, ymax = ax.get_ylim()
ax.set_xlim(xmin - 0.12 * (xmax - xmin), xmax + 0.12 * (xmax - xmin))
ax.set_ylim(ymin - 0.12 * (ymax - ymin), ymax + 0.12 * (ymax - ymin))
xmin, xmax = ax.get_xlim()
ymin, ymax = ax.get_ylim()
TG, AG = np.meshgrid(
    np.linspace(xmin, xmax, 12),
    np.linspace(ymin, ymax, 8),
)
ax.quiver(
    TG,
    AG,
    omega(AG),
    K * np.sin(TG),
    color="0.8",
    alpha=0.85,
    angles="xy",
    scale_units="xy",
    scale=2.5,
    width=0.004,
    pivot="mid",
    zorder=0,
)

fig.tight_layout()
fig.savefig(Path(__file__).with_name("trajectory.svg"))
