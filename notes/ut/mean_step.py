#!/usr/bin/env python3
"""Local decomposition of the perturbed mean update at one kick-drift step."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

dt, K, arc, r = 0.1, 0.05, 2.0, 0.14
a0, theta0 = 1.0, np.pi / 2
omega = lambda a: np.exp(-1.5 * a)
omega_p = lambda a: -1.5 * omega(a)
omega_pp = lambda a: 2.25 * omega(a)

# Nominal trajectory.
a, theta = a0, theta0
A, T = [a], [theta]
while theta < theta0 + arc:
    a += dt * K * np.sin(theta)
    theta += dt * omega(a)
    A.append(a)
    T.append(theta)
N = len(A) - 1

# Propagate the initial circle boundary and keep its snapshots.
phi = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
shape_a0 = a0 + r * np.cos(phi)
shape_t0 = theta0 + r * np.sin(phi)
shapes = [(shape_a0.copy(), shape_t0.copy())]
shape_a, shape_t = shape_a0.copy(), shape_t0.copy()
for _ in range(N):
    shape_a += dt * K * np.sin(shape_t)
    shape_t += dt * omega(shape_a)
    shapes.append((shape_a.copy(), shape_t.copy()))

# One step where all terms are visible.
k = 1
sa, st = shapes[k]
m_a, m_t = np.mean(sa) - A[k], np.mean(st) - T[k]
da, dt_ = sa - A[k], st - T[k]
S = np.array(
    [
        [np.mean(da * da), np.mean(da * dt_)],
        [np.mean(da * dt_), np.mean(dt_ * dt_)],
    ]
)

g = A[k + 1]
J = np.array(
    [
        [1.0, dt * K * np.cos(T[k])],
        [dt * omega_p(g), 1.0 + dt * omega_p(g) * dt * K * np.cos(T[k])],
    ]
)
mk = np.array([m_a, m_t])
Jm = J @ mk
B = dt * K * np.sin(T[k]) / 2 * S[1, 1]
kick = np.array([-B, -dt * omega_p(g) * B])
v = np.array([1.0, dt * K * np.cos(T[k])])
freq = np.array([0.0, dt * omega_pp(g) / 2 * (v @ S @ v)])

# Convert (a, theta) components to plot coordinates (theta, a).
def plot_vec(vec):
    return np.array([vec[1], vec[0]])

mkp, Jmp, kickp, freqp = map(plot_vec, (mk, Jm, kick, freq))
p1 = Jmp
p2 = Jmp + kickp
p3 = Jmp + kickp + freqp

fig, ax = plt.subplots(figsize=(8, 4))


def arrow(start, end, color, ls="-", lw=1.8):
    ax.annotate(
        "",
        xy=end,
        xytext=start,
        arrowprops=dict(
            arrowstyle="->", color=color, lw=lw, linestyle=ls, shrinkA=0, shrinkB=0
        ),
    )


arrow([0, 0], p1, "C0")
arrow(p1, p2, "C1")
arrow(p2, p3, "C2")
arrow([0, 0], p3, "k", ls="--", lw=1.2)
arrow([0, 0], mkp, "0.5", ls=":", lw=1.2)

pts = np.vstack([[0, 0], mkp, Jmp, kickp, freqp, p1, p2, p3])
xmin, xmax = pts[:, 0].min(), pts[:, 0].max()
ymin, ymax = pts[:, 1].min(), pts[:, 1].max()
ax.set_xlim(xmin - 0.18 * (xmax - xmin), xmax + 0.18 * (xmax - xmin))
ax.set_ylim(ymin - 0.18 * (ymax - ymin), ymax + 0.18 * (ymax - ymin))
ax.axhline(0, color="0.9", lw=0.8)
ax.axvline(0, color="0.9", lw=0.8)
ax.set_xlabel(r"$\Delta\theta$")
ax.set_ylabel(r"$\Delta a$")

handles = [
    Line2D([0], [0], color="C0", lw=1.8),
    Line2D([0], [0], color="C1", lw=1.8),
    Line2D([0], [0], color="C2", lw=1.8),
    Line2D([0], [0], color="k", lw=1.2, ls="--"),
    Line2D([0], [0], color="0.5", lw=1.2, ls=":"),
]
labels = [
    r"$J_k m_k$",
    "kick curvature",
    "freq. curvature",
    r"$m_{k+1}$",
    r"$m_k$",
]
ax.legend(handles, labels, loc="upper right", fontsize=8, frameon=False)

fig.tight_layout()
fig.savefig(Path(__file__).with_name("mean_step.svg"))
