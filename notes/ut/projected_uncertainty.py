#!/usr/bin/env python3
"""Visualize v_k^T S_k v_k at the point marked in linear_step.svg.

The marked distribution in `linear_step.py` is the mean perturbation on the
circle ||m_k|| = 0.1 that maximizes the Monte Carlo / first-order difference
(selected index 79, alpha ~ 158 deg).  Its covariance is the P_k used there.

State order is (a, theta); plotting order is (theta, a).
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Parameters shared with linear_step.py.
Δt = 1.0
K = 0.5
a0, θ0 = 0.0, 2.8
P_state = np.array([[0.1, 0.05], [0.05, 0.1]])

# Mean perturbation at the selected point (state order (a, theta)).
m_state = np.array([-0.09271838545667874, 0.037460659341591])

# Swap (a, theta) -> plotting order (theta, a).
perm = [1, 0]
P_plot = P_state[np.ix_(perm, perm)]
m_plot = m_state[perm]
S_state = P_state + np.outer(m_state, m_state)
S_plot = S_state[np.ix_(perm, perm)]

# Kicked action g(a, theta) = a + Δt K sin(theta) and its gradient at (a0, θ0).
g0 = a0 + Δt * K * np.sin(θ0)
v_state = np.array([1.0, Δt * K * np.cos(θ0)])
v_plot = v_state[perm]             # covector components in (theta, a)

sigma2 = float(v_state @ S_state @ v_state)
sigma = np.sqrt(sigma2)
var_g = float(v_state @ P_state @ v_state)
mean_g = float(v_state @ m_state)

print(f"v_k = {v_state}")
print(f"m_k = {m_state}")
print(f"S_k =\n{S_state}")
print(f"v_k^T S_k v_k = {sigma2:.8f}, sqrt = {sigma:.8f}")
print(f"v_k^T P_k v_k = {var_g:.8f}")
print(f"(v_k^T m_k)^2 = {mean_g**2:.8f}")
print(f"v_k^T m_k = {mean_g:.8f}")


def ellipse_points(center, mat, n=400):
    """1-sigma contour of a second-moment matrix in plotting coordinates."""
    L = np.linalg.cholesky(mat)
    angle = np.linspace(0.0, 2.0 * np.pi, n)
    unit = np.vstack([np.cos(angle), np.sin(angle)])
    return center[:, None] + L @ unit


nominal = np.array([θ0, a0])
selected_mean = np.array([θ0, a0]) + m_plot

fig, (ax, axw) = plt.subplots(
    1, 2, figsize=(11.6, 5.2), gridspec_kw={"width_ratios": [1.25, 1.0]}
)

# ---------------------------------------------------------------------------
# Left: state-plane geometry.
# ---------------------------------------------------------------------------
# Ellipses: P around the selected mean, S around the nominal trajectory.
ell_P = ellipse_points(selected_mean, P_plot)
ell_S = ellipse_points(nominal, S_plot)
ax.fill(ell_P[0], ell_P[1], color="C3", alpha=0.12, zorder=1)
ax.plot(ell_P[0], ell_P[1], color="C3", lw=1.8, zorder=3,
        label=r"$P_k^*$ (centrada en $x_k+\mu_k^*$)")
ax.plot(ell_S[0], ell_S[1], color="C0", lw=1.8, ls="--", zorder=2,
        label=r"$S_k=P_k^*+\mu_k^*(\mu_k^*)^T$ (about $x_k$)")

# Lines of constant linearized kicked action g = g0 + v_k^T delta x.
xmin, xmax = θ0 - 0.68, θ0 + 0.68
ymin, ymax = -0.58, 0.42
xx = np.linspace(xmin, xmax, 2)
line_kw = dict(color="0.65", lw=1.0, zorder=0)
ax.plot(xx, a0 - v_plot[0] * (xx - θ0), **line_kw)
ax.plot(xx, a0 - v_plot[0] * (xx - θ0) + 2.0 * sigma, **line_kw)
ax.plot(xx, a0 - v_plot[0] * (xx - θ0) - 2.0 * sigma, **line_kw)

# Tangent lines to the S ellipse: v_k^T delta x = +/- sigma.
for sign in (+1, -1):
    ax.plot(
        xx,
        a0 - v_plot[0] * (xx - θ0) + sign * sigma,
        color="C2",
        lw=1.6,
        ls=(-0.0, (6, 4)),
        zorder=2,
    )
ax.plot([], [], color="C2", lw=1.6, ls="--",
        label=r"$g-g_0=\pm\sqrt{v_k^T S_k v_k}$")

# Covector direction (Euclidean normal to the g = const lines in the plot).
normal = v_plot / np.linalg.norm(v_plot)
arrow_len = 0.19
ax.annotate(
    "",
    xy=nominal + arrow_len * normal,
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="C1", lw=2.0),
    zorder=6,
)
ax.text(
    nominal[0] + arrow_len * normal[0] + 0.015,
    nominal[1] + arrow_len * normal[1] + 0.015,
    r"$v_k$",
    color="C1",
    fontsize=12,
    zorder=7,
)

ax.plot(nominal[0], nominal[1], "o", color="C0", ms=6, zorder=5)
ax.plot(selected_mean[0], selected_mean[1], "*", color="C3", ms=13, zorder=6)
ax.annotate(
    r"$x_k$",
    xy=(nominal[0], nominal[1]),
    xytext=(-14, 10),
    textcoords="offset points",
    color="C0",
    fontsize=10,
)
ax.annotate(
    r"$x_k+\mu_k^*$",
    xy=(selected_mean[0], selected_mean[1]),
    xytext=(12, 10),
    textcoords="offset points",
    color="C3",
    fontsize=10,
)

ax.text(
    xmin + 0.03,
    ymin + 0.03,
    "\n".join(
        [
            rf"$v_k=(1,\;\Delta t\,u'(\theta_k))=({v_state[0]:.3f},\;{v_state[1]:.3f})$",
            rf"$v_k^T S_k v_k={sigma2:.5f}$",
            rf"$\sqrt{{v_k^T S_k v_k}}={sigma:.4f}$",
            rf"$v_k^T P_k v_k={var_g:.5f}$",
            rf"$(v_k^T m_k)^2={mean_g**2:.5f}$",
        ]
    ),
    fontsize=8,
    va="bottom",
    ha="left",
    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.8", alpha=0.9),
    zorder=10,
)

ax.set_xlim(xmin, xmax)
ax.set_ylim(ymin, ymax)
ax.set_aspect("equal")
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")
ax.set_title(r"State plane: projection of $S_k$ onto $g$", fontsize=11)
ax.legend(loc="upper right", fontsize=8, frameon=False)

# ---------------------------------------------------------------------------
# Right: nonlinear frequency map and curvature bias.
# ---------------------------------------------------------------------------
g = np.linspace(-0.35, 0.65, 400)
ω = np.exp(-1.5 * g)
ω0 = np.exp(-1.5 * g0)
ωp = -1.5 * ω0
ωpp = 2.25 * ω0
Δω_curv = 0.5 * ωpp * sigma2
ω_quad = ω0 + ωp * (g - g0) + 0.5 * ωpp * (g - g0) ** 2

axw.axvspan(g0 - sigma, g0 + sigma, color="C0", alpha=0.10, zorder=0)
axw.axvline(g0, color="C0", lw=1.0, ls=":", zorder=1)
axw.plot(g, ω, color="C1", lw=2.2, label=r"$\omega(g)=e^{-3g/2}$", zorder=3)
mask = np.abs(g - g0) <= sigma
axw.plot(
    g[mask],
    ω_quad[mask],
    color="C2",
    lw=1.8,
    ls="--",
    label=r"quadratic Taylor of $\omega$",
    zorder=4,
)

# Curvature contribution to the mean frequency.
axw.annotate(
    "",
    xy=(g0, ω0 + Δω_curv),
    xytext=(g0, ω0),
    arrowprops=dict(arrowstyle="<->", color="0.25", lw=1.4),
    zorder=5,
)
axw.text(
    g0 + 0.045,
    ω0 + 0.55 * Δω_curv,
    r"$\frac{1}{2}\omega''(g_0)\,v_k^T S_k v_k$"
    + f"\n$= {Δω_curv:.4f}$",
    fontsize=8,
    color="0.2",
    va="center",
    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85),
)
axw.axhline(ω0 + Δω_curv, color="C2", lw=1.0, ls=":", alpha=0.8, zorder=1)
axw.axhline(ω0, color="C1", lw=1.0, ls=":", alpha=0.6, zorder=1)

axw.plot([g0], [ω0], "o", color="C1", ms=5, zorder=6)
axw.text(
    g0 - 0.03,
    ω0 - 0.10,
    r"$\omega(g_0)$",
    color="C1",
    fontsize=9,
    ha="right",
)

axw.text(
    0.03,
    0.04,
    "\n".join(
        [
            rf"$\sigma_g=\sqrt{{v_k^T S_k v_k}}={sigma:.4f}$",
            rf"$\omega(g_0)={ω0:.4f}$",
            rf"$\Delta\omega_{{\rm curv}}={Δω_curv:.4f}$",
            rf"$\omega'(g_0)\,v_k^T m_k={ωp*mean_g:.4f}$",
        ]
    ),
    transform=axw.transAxes,
    fontsize=8,
    va="bottom",
    ha="left",
    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.8", alpha=0.9),
    zorder=10,
)

axw.set_xlim(g[0], g[-1])
axw.set_ylim(0.25, 1.75)
axw.set_xlabel(r"$g=a_{k+1}$")
axw.set_ylabel(r"$\omega(g)$")
axw.set_title(r"Drift frequency: curvature converts $v_k^T S_k v_k$ into a mean bias", fontsize=11)
axw.legend(loc="upper right", fontsize=8, frameon=False)
axw.grid(True, color="0.92", lw=0.7)

fig.tight_layout()
out = Path(__file__).with_name("projected_uncertainty.svg")
fig.savefig(out, bbox_inches="tight", pad_inches=0.05)
print(f"Wrote {out}")
