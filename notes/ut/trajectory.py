#!/usr/bin/env python3
"""A short kick-drift arc for omega(a) = exp(-3a/2), plus a morphed shape."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

dt, K, arc = 0.1, 0.05, 1.0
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
r = 0.03
phi = np.linspace(0, 2 * np.pi, 200)
shape_a0 = a0 + r * np.cos(phi)
shape_t0 = theta0 + r * np.sin(phi)
shape_a, shape_t = shape_a0.copy(), shape_t0.copy()
for _ in range(N):
    shape_a += dt * K * np.sin(shape_t)
    shape_t += dt * omega(shape_a)

plt.plot(T, A, lw=1)
plt.plot(shape_t0, shape_a0, lw=1)
plt.plot(shape_t, shape_a, lw=1)
plt.xlabel(r"$\theta$")
plt.ylabel(r"$a$")
plt.tight_layout()
plt.savefig(Path(__file__).with_name("trajectory.svg"))
