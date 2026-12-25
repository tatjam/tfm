#!/usr/bin/env python3
"""Kick-drift trajectory for omega(a) = exp(-3a/2), saved as SVG."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

dt, K, N = 0.1, 0.1, 800
a, theta = 1.0, np.pi / 2
omega = lambda a: np.exp(-1.5 * a)

A, T = [a], [theta]
for _ in range(N):
    a += dt * K * np.sin(theta)
    theta += dt * omega(a)
    A.append(a)
    T.append(theta)

plt.plot(T, A, lw=1)
plt.xlabel(r"$\theta$")
plt.ylabel(r"$a$")
plt.tight_layout()
plt.savefig(Path(__file__).with_name("trajectory.svg"))
