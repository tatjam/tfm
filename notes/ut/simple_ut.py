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
  * kappa = 1 (n + kappa = 3, the 3-point Gauss-Hermite / Gaussian-moment
    choice for n = 2),
  * Cholesky square root A A^T = P,
  * 2n + 1 = 5 sigma points: center weight W_0 = 1/3, outer weights 1/6.

It compares the resulting theta-theta covariance against:
  * the exact closed form from notes/ut.typ, and
  * the erroneous Gaussian/Stein resampling approximation.

It also includes `non_resampling_ut_theta`, i.e. a single UT propagation
from step 0 directly to step k through the closed-form flow.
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


def ut_step(mu, P, dt, kappa=1.0):
    """One simplest-UT step for the model above.

    n = len(mu) = 2, alpha = 1, beta = 0 is irrelevant for the covariance.
    With kappa = 1 and n = 2: W_0 = 1/3 and W_i = 1/6 for each of the
    four symmetric sigma points (n + kappa = 3).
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


def non_resampling_ut_theta(k, dt=DT, kappa=1.0):
    """Single UT from step 0 directly to step k (no intermediate resampling)."""
    n = len(MU0)
    kappa = float(kappa)
    A = np.linalg.cholesky(P0)
    scale = math.sqrt(n + kappa)

    points = [MU0]
    weights = [kappa / (n + kappa)]
    for i in range(n):
        v = scale * A[:, i]
        points.append(MU0 + v)
        points.append(MU0 - v)
        weights.append(1.0 / (2.0 * (n + kappa)))
        weights.append(1.0 / (2.0 * (n + kappa)))

    points = np.asarray(points)
    weights = np.asarray(weights)
    propagated = np.column_stack(
        [
            points[:, 0],
            points[:, 1] + k * dt * omega(points[:, 0]),
        ]
    )
    new_mu = weights @ propagated
    diffs = propagated - new_mu
    return float((diffs[:, 1] ** 2) @ weights)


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
    oneshot_theta = np.array([non_resampling_ut_theta(int(k)) for k in ks])
    exact = exact_theta(ks)
    closure = gaussian_closure_theta(ks)

    fig, ax_err = plt.subplots(figsize=(8, 4.5), constrained_layout=True)

    # k=0 and k=1 give zero closure error; use k >= 2 on log-log axes.
    # All three errors scale as k^2, so they become straight, separated lines.
    sk = ks[2:]
    # Put the dashed closure curve on top; it is almost indistinguishable
    # from the sequential UT curve with kappa=1.
    ax_err.plot(
        sk,
        exact[2:] - ut_theta[2:],
        label="exact - sequential UT",
        lw=2.4,
        alpha=0.65,
    )
    ax_err.plot(
        sk,
        exact[2:] - closure[2:],
        "--",
        label="exact - closure",
        lw=1.8,
        zorder=4,
    )
    ax_err.plot(
        sk,
        exact[2:] - oneshot_theta[2:],
        "-.",
        label="exact - one-shot UT",
        lw=1.6,
    )
    ax_err.set_xscale("log")
    ax_err.set_yscale("log")
    ax_err.set_xlabel(r"step $k$")
    ax_err.set_ylabel(r"$P^{\theta\theta}_{\mathrm{exact}}-P^{\theta\theta}_k$")
    ax_err.set_title(r"$\theta$-$\theta$ covariance error for $dt=1$, $\kappa=1$")
    ax_err.legend()
    ax_err.grid(True, which="both", alpha=0.3)

    out_svg = Path(__file__).with_name("theta_theta_covariance.svg")
    out_png = Path(__file__).with_name("theta_theta_covariance.png")
    fig.savefig(out_svg)
    fig.savefig(out_png, dpi=160)
    print(f"Saved {out_svg}")
    print(f"Saved {out_png}")

    print("\nSelected values:")
    print(
        f"{'k':>5} {'exact':>16} {'closure':>16} "
        f"{'sequential UT':>16} {'one-shot UT':>16}"
    )
    for k in (0, 1, 10, 100, 500, 1000, 2000):
        print(
            f"{k:5d} {exact[k]:16.10f} {closure[k]:16.10f} "
            f"{ut_theta[k]:16.10f} {oneshot_theta[k]:16.10f}"
        )

    # One-shot (non-resampling) UT.
    V_oneshot = non_resampling_ut_theta(1) - P0[1, 1]
    print("\nNon-resampling UT (kappa=1):")
    print(f"  V_exact   = {V:.12e}")
    print(f"  V_oneshot = {V_oneshot:.12e}")
    print(f"  V_oneshot/V_exact = {V_oneshot / V:.12f}")
    for k in (1, 100, 1000):
        p_oneshot = non_resampling_ut_theta(k)
        print(
            f"  k={k:4d}: exact={exact_theta(k):.12f}, "
            f"oneshot={p_oneshot:.12f}, "
            f"exact-oneshot={exact_theta(k) - p_oneshot:.3e}"
        )


if __name__ == "__main__":
    main()
