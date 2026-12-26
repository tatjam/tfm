#!/usr/bin/env python3
"""Visualize only the frequency-curvature term

    (Δt ω''(a_{k+1}) / 2) (v_k^T S_k v_k) [0, 1]^T,

using the marked distribution from linear_step.py.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Same parameters as linear_step.py.
Δt = 1.0
K = 0.5
a0, θ0 = 0.0, 2.8
P_state = np.array([[0.1, 0.05], [0.05, 0.1]])
m_state = np.array([-0.09271838545667874, 0.037460659341591])

perm = [1, 0]  # state order (a, θ) -> plot order (θ, a)
P_plot = P_state[np.ix_(perm, perm)]
m_plot = m_state[perm]
S_state = P_state + np.outer(m_state, m_state)
S_plot = S_state[np.ix_(perm, perm)]

g0 = a0 + Δt * K * np.sin(θ0)
v_state = np.array([1.0, Δt * K * np.cos(θ0)])
v_plot = v_state[perm]

sigma2 = float(v_state @ S_state @ v_state)
sigma = np.sqrt(sigma2)

ω0 = np.exp(-1.5 * g0)
ωpp = 2.25 * ω0
Δω_curv = 0.5 * ωpp * sigma2
Δθ_curv = Δt * Δω_curv

print(f"v_k = {v_state}")
print(f"v_k^T S_k v_k = {sigma2:.8f}")
print(f"sqrt(v_k^T S_k v_k) = {sigma:.8f}")
print(f"ω''(a_(k+1)) = {ωpp:.8f}")
print(f"Δt ω''(a_(k+1)) / 2 * v_k^T S_k v_k = {Δθ_curv:.8f}")


def ellipse_points(center, mat, n=400):
    L = np.linalg.cholesky(mat)
    angle = np.linspace(0.0, 2.0 * np.pi, n)
    u = np.vstack([np.cos(angle), np.sin(angle)])
    return center[:, None] + L @ u


fig, (ax1, ax2, ax3) = plt.subplots(
    1, 3, figsize=(13.0, 4.2), gridspec_kw={"width_ratios": [1.15, 1.0, 0.95]}
)

# ---------------------------------------------------------------------------
# 1. Project the S_k ellipse onto g = a + Δt u(θ).
# ---------------------------------------------------------------------------
origin = np.zeros(2)
ell = ellipse_points(origin, S_plot)
ax1.fill(ell[0], ell[1], color="C0", alpha=0.15, zorder=2)
ax1.plot(ell[0], ell[1], color="C0", lw=1.8, zorder=3,
         label=r"$S_k$ about nominal")

xmin, xmax = -0.70, 0.70
ymin, ymax = -0.58, 0.58
xx = np.linspace(xmin, xmax, 2)
# g - g0 = δa + α δθ  ->  δa = -α δθ + c
slope = -v_plot[0]
band_low = slope * xx - sigma
band_high = slope * xx + sigma
ax1.fill_between(xx, band_low, band_high, color="C2", alpha=0.08, zorder=0)
ax1.plot(xx, slope * xx, color="0.65", lw=1.0, zorder=1)
for sign in (+1, -1):
    ax1.plot(
        xx,
        slope * xx + sign * sigma,
        color="C2",
        lw=1.6,
        ls="--",
        zorder=2,
    )
ax1.plot([], [], color="C2", lw=1.6, ls="--",
         label=r"$g-g_0=\pm\sqrt{v_k^T S_k v_k}$")

normal = v_plot / np.linalg.norm(v_plot)
arrow_len = 0.20
ax1.annotate(
    "",
    xy=arrow_len * normal,
    xytext=origin,
    arrowprops=dict(arrowstyle="-|>", color="C1", lw=2.0),
    zorder=6,
)
ax1.text(
    arrow_len * normal[0] - 0.06,
    arrow_len * normal[1] + 0.08,
    r"$v_k$",
    color="C1",
    fontsize=11,
    ha="center",
    zorder=7,
    bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85),
)

ax1.text(
    0.03,
    0.04,
    "\n".join(
        [
            r"projection of $\mathrm{pert}(x_k)$ onto $g$:",
            rf"$v_k^T S_k v_k={sigma2:.5f}$",
            rf"$\sigma_g=\sqrt{{v_k^T S_k v_k}}={sigma:.4f}$",
        ]
    ),
    transform=ax1.transAxes,
    fontsize=8,
    va="bottom",
    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", alpha=0.9),
    zorder=10,
)

ax1.set_xlim(xmin, xmax)
ax1.set_ylim(ymin, ymax)
ax1.set_aspect("equal")
ax1.set_xlabel(r"$\delta\theta$")
ax1.set_ylabel(r"$\delta a$")
ax1.set_title(r"1. Project onto $g=a+\Delta t\,u(\theta)$", fontsize=10)
ax1.legend(loc="upper right", fontsize=8, frameon=False)

# ---------------------------------------------------------------------------
# 2. Curvature of ω turns E[(δg)^2] into a mean frequency shift.
# ---------------------------------------------------------------------------
dg = np.linspace(-0.62, 0.62, 400)
r = 0.5 * ωpp * dg**2
ax2.axvspan(-sigma, sigma, color="C0", alpha=0.12, zorder=0)
ax2.plot(dg, r, color="C1", lw=2.2, zorder=3,
         label=r"$\frac{1}{2}\omega''(g_0)(\delta g)^2$")
ax2.axhline(Δω_curv, color="C2", lw=1.4, ls="--", zorder=2,
            label=r"$\mathbb{E}[r]=\frac{1}{2}\omega''(g_0)\sigma_g^2$")
ax2.annotate(
    "",
    xy=(0.0, Δω_curv),
    xytext=(0.0, 0.0),
    arrowprops=dict(arrowstyle="<->", color="0.25", lw=1.4),
    zorder=5,
)
ax2.text(
    0.035,
    0.45 * Δω_curv,
    rf"$\Delta\omega_{{\rm curv}}={Δω_curv:.4f}$",
    fontsize=8,
    color="0.2",
    va="center",
    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85),
)
ax2.text(
    0.03,
    0.04,
    rf"$g_0=a_{{k+1}}={g0:.4f}$" + "\n" + rf"$\omega''(g_0)={ωpp:.4f}$",
    transform=ax2.transAxes,
    fontsize=8,
    va="bottom",
    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", alpha=0.9),
    zorder=10,
)
ax2.set_xlim(dg[0], dg[-1])
ax2.set_ylim(0.0, 0.38)
ax2.set_xlabel(r"$\delta g$")
ax2.set_ylabel("frequency correction")
ax2.set_title(r"2. Curvature averages $\delta g^2$", fontsize=10)
ax2.grid(True, color="0.92", lw=0.7)
ax2.legend(loc="upper center", fontsize=8, frameon=False)

# ---------------------------------------------------------------------------
# 3. Output: purely a θ component at k+1.
# ---------------------------------------------------------------------------
labels = [r"$a$ component", r"$\theta$ component"]
values = [0.0, Δθ_curv]
colors = ["0.75", "C3"]
bars = ax3.barh([0, 1], values, color=colors, height=0.45, zorder=3)
ax3.axvline(0.0, color="0.3", lw=0.8, zorder=2)
ax3.set_yticks([0, 1])
ax3.set_yticklabels(labels, fontsize=9)
ax3.set_xlim(-0.005, 0.115)
ax3.set_ylim(-0.6, 1.9)
ax3.set_xlabel(r"perturbation component at $k+1$")
ax3.set_title(r"3. Pure $\theta$-shift at $k+1$", fontsize=10)
ax3.grid(True, axis="x", color="0.92", lw=0.7, zorder=0)
ax3.text(
    Δθ_curv + 0.004,
    1,
    rf"${Δθ_curv:.4f}$",
    va="center",
    ha="left",
    fontsize=9,
    color="C3",
)
ax3.text(
    0.004,
    0,
    r"$0$",
    va="center",
    ha="left",
    fontsize=9,
    color="0.4",
)
ax3.text(
    0.98,
    0.96,
    r"$\mathrm{pert}(\mu_{k+1})_{\rm curv}$" + "\n" +
    r"$=\dfrac{\Delta t\,\omega''(a_{k+1})}{2}\,(v_k^T S_k v_k)\,[0,1]^T$",
    transform=ax3.transAxes,
    fontsize=8,
    ha="right",
    va="top",
    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", alpha=0.9),
    zorder=10,
)

fig.tight_layout()
out = Path(__file__).with_name("curvature_term.svg")
fig.savefig(out, bbox_inches="tight", pad_inches=0.05)
print(f"Wrote {out}")
