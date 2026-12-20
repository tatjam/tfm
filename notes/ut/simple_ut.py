#!/usr/bin/env python3
"""Simplest sequential UT for the two-state log-a model in notes/ut.typ.

Model:
    a_{k+1} = a_k,
    theta_{k+1} = theta_k + omega(a_k) dt,
    omega(a) = sqrt(1 / e^(3 a)) = exp(-3 a / 2).

The initial state is Gaussian:
    mu_0 = (nu, 0)^T,
    P_0  = diag(eta, 0.01),
with
    eta = ln(1 + 5 / 95^2),  nu = ln(95) - eta / 2,
so that exp(a_0) has mean 95 and variance 5.

This script implements the simplest possible UT:
  * n = 2 state dimensions,
  * kappa = 0 (so the central weight W_0 is zero),
  * Cholesky square root A A^T = P,
  * 2n + 1 = 5 sigma points, of which the four symmetric points have
    weight 1 / (2n) = 1/4.

It compares the resulting theta-theta covariance against:
  * the exact closed form from notes/ut.typ, and
  * the erroneous Gaussian/Stein resampling approximation.
"""

from pathlib import Path
import math

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Model and example parameters -------------------------------------------------

MU_PHYS = 95.0
VAR_PHYS = 5.0
ETA = math.log1p(VAR_PHYS / MU_PHYS**2)
NU = math.log(MU_PHYS) - ETA / 2
DT = 1.0

MU0 = np.array([NU, 0.0])
P0 = np.diag([ETA, 0.01])

# Exact constants (see notes/ut/derive_constants.py) --------------------------

M = math.exp(-1.5 * NU + 9.0 * ETA / 8.0)
C = -1.5 * ETA * M
V = math.exp(-3.0 * NU + 4.5 * ETA) - M * M
D = 0.0


def omega(a):
    return np.exp(-1.5 * a)


def ut_step(mu, P, dt, kappa=0.0):
    """One simplest-UT step for the model above.

    n = len(mu) = 2, alpha = 1, beta = 0 is irrelevant for the covariance.
    With kappa = 0: W_0 = 0 and W_i = 1/(2n) = 1/4 for the four symmetric
    sigma points.
    """
    n = len(mu)
    kappa = float(kappa)
    A = np.linalg.cholesky(P)
    scale = math.sqrt(n + kappa)

    points = [mu]
    weights = [kappa / (n + kappa)]
    for i in range(n):
        v = scale * A[:, i]
        points.append(mu + v)
        points.append(mu - v)
        weights.append(1.0 / (2.0 * (n + kappa)))
        weights.append(1.0 / (2.0 * (n + kappa)))

    points = np.asarray(points)
    weights = np.asarray(weights)

    propagated = np.column_stack(
        [
            points[:, 0],
            points[:, 1] + omega(points[:, 0]) * dt,
        ]
    )

    new_mu = weights @ propagated
    diffs = propagated - new_mu
    new_P = (diffs.T * weights) @ diffs
    return new_mu, new_P


def run_ut(kmax, dt=DT):
    mu = MU0.copy()
    P = P0.copy()
    ut_theta = np.empty(kmax + 1)
    for k in range(kmax + 1):
        ut_theta[k] = P[1, 1]
        if k < kmax:
            mu, P = ut_step(mu, P, dt)
    return ut_theta


def exact_theta(k, dt=DT):
    return P0[1, 1] + 2.0 * D * k * dt + V * (k * dt) ** 2


def gaussian_closure_theta(k, dt=DT):
    # From the erroneous Gaussian/Stein resampling approximation in the note.
    return (
        P0[1, 1]
        + V * k * dt**2
        + (C * C / P0[0, 0]) * k * (k - 1) * dt**2
    )


def main():
    kmax = 2000
    ks = np.arange(kmax + 1)
    ut_theta = run_ut(kmax)
    exact = exact_theta(ks)
    closure = gaussian_closure_theta(ks)

    fig, (ax_cov, ax_err) = plt.subplots(
        2, 1, figsize=(8, 6.5), sharex=True, constrained_layout=True
    )

    ax_cov.plot(ks, exact, label="exact closed form", lw=2.0)
    ax_cov.plot(
        ks,
        closure,
        "--",
        label="Gaussian/Stein closure",
        lw=1.6,
    )
    ax_cov.plot(
        ks,
        ut_theta,
        ":",
        label="simplest sequential UT (kappa=0)",
        lw=2.0,
    )
    ax_cov.set_ylabel(r"$P_k^{\theta\theta}$")
    ax_cov.set_title(r"$\theta$-$\theta$ covariance for $dt=1$")
    ax_cov.legend()
    ax_cov.grid(True, alpha=0.3)

    # On the full scale the three curves overlap, so also show the error
    # relative to the exact covariance.
    ax_err.plot(ks, exact - closure, "--", label="exact - closure", lw=1.6)
    ax_err.plot(ks, exact - ut_theta, label="exact - simplest UT", lw=2.0)
    ax_err.set_xlabel(r"step $k$")
    ax_err.set_ylabel(r"$P^{\theta\theta}_{\mathrm{exact}}-P^{\theta\theta}_k$")
    ax_err.legend()
    ax_err.grid(True, alpha=0.3)

    out_svg = Path(__file__).with_name("theta_theta_covariance.svg")
    out_png = Path(__file__).with_name("theta_theta_covariance.png")
    fig.savefig(out_svg)
    fig.savefig(out_png, dpi=160)
    print(f"Saved {out_svg}")
    print(f"Saved {out_png}")

    print("\nSelected values:")
    print(f"{'k':>5} {'exact':>16} {'closure':>16} {'UT':>16}")
    for k in (0, 1, 10, 100, 500, 1000, 2000):
        print(
            f"{k:5d} {exact[k]:16.10f} {closure[k]:16.10f} "
            f"{ut_theta[k]:16.10f}"
        )


if __name__ == "__main__":
    main()
