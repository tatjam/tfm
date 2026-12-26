#!/usr/bin/env python3
"""Step-by-step figures for the quadratic terms in notes/ut.typ.

Uses the selected distribution from linear_step.py (index 79, alpha ~ 158 deg).

Outputs: ellipsoid_projection.svg  -- first figure: S_k projected by v_k curvature_bias.svg        -- second figure: curvature of omega -> mean bias
    theta_bias.svg            -- third figure: pure theta component at k+1
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from params import Δt, K, a0, θ0, P_k as P_state, m_state

# State order (a, theta); plotting order (theta, a).
perm = [1, 0]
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

HERE = Path(__file__).resolve().parent


def ellipse_points(center, mat, n=500):
    """1-sigma ellipse contour of a positive-definite 2x2 matrix."""
    L = np.linalg.cholesky(mat)
    angle = np.linspace(0.0, 2.0 * np.pi, n)
    u = np.vstack([np.cos(angle), np.sin(angle)])
    return center[:, None] + L @ u


def save(fig, name):
    out = HERE / name
    fig.savefig(out, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    print(f"Wrote {out}")


# ---------------------------------------------------------------------------
# Step 1: ellipsoid S_k projected by v_k.
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.4, 5.7))

xlim = (θ0 - 0.68, θ0 + 0.68)
ylim = (-0.62, 0.55)

nominal = np.array([θ0, a0])
selected_mean = nominal + m_plot

ell_S = ellipse_points(nominal, S_plot)

ax.plot(
    ell_S[0],
    ell_S[1],
    color="C0",
    lw=2.0,
    ls="--",
    zorder=2,
    label=r"$S_k=P_k^*+\mu_k^*(\mu_k^*)^T$",
)

slope = -v_plot[0]
xx = np.linspace(xlim[0], xlim[1], 2)

# Faint topographic background: filled contours + level lines of F^a.
θ_grid = np.linspace(xlim[0], xlim[1], 400)
a_grid = np.linspace(ylim[0], ylim[1], 350)
TH, AA = np.meshgrid(θ_grid, a_grid)
FA = AA + Δt * K * np.sin(TH)
levels = np.linspace(FA.min(), FA.max(), 17)
ax.contourf(TH, AA, FA, levels=levels, cmap="YlGnBu", alpha=0.24, zorder=0)
ax.contour(
    TH,
    AA,
    FA,
    levels=levels,
    colors="0.45",
    linewidths=0.45,
    alpha=0.55,
    zorder=0.8,
)
ax.plot(
    [],
    [],
    color="0.45",
    lw=0.7,
    label=r"niveles de $F^a$",
)

# Linearized level lines of v_k^T x_k^*: center and +/- projected width.
ax.plot(xx, a0 + slope * (xx - θ0), color="0.65", lw=1.1, zorder=1)
for sign in (+1, -1):
    ax.plot(
        xx,
        a0 + slope * (xx - θ0) + sign * sigma,
        color="0.45",
        lw=1.2,
        ls="--",
        zorder=2,
    )
ax.plot(
    [],
    [],
    color="0.45",
    lw=1.2,
    ls="--",
    label=r"$v_k^T x_k^*=\pm\sqrt{v_k^TS_kv_k}$",
)

# Normal v_k to the exact F^a level curve at x_k.
normal = v_plot / np.linalg.norm(v_plot)
tangent_plot = np.array([1.0, slope])
tangent_unit = tangent_plot / np.linalg.norm(tangent_plot)

arrow_len = 0.24
ax.annotate(
    "",
    xy=nominal + arrow_len * normal,
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="C1", lw=2.2),
    zorder=6,
)
ax.text(
    nominal[0] + arrow_len * normal[0] + 0.05,
    nominal[1] + arrow_len * normal[1] - 0.04,
    r"$v_k$",
    color="C1",
    fontsize=12,
    ha="center",
    zorder=7,
)

# Right-angle marker between v_k and the F^a level tangent.
s_ra = 0.032
p1 = nominal + s_ra * tangent_unit
p2 = p1 + s_ra * normal
p3 = nominal + s_ra * normal
ax.plot(
    [p1[0], p2[0], p3[0]],
    [p1[1], p2[1], p3[1]],
    color="C1",
    lw=1.3,
    zorder=5,
)

ax.plot(nominal[0], nominal[1], "o", color="C0", ms=6, zorder=5)
ax.plot(selected_mean[0], selected_mean[1], "*", color="C3", ms=14, zorder=6)
ax.annotate(
    r"$x_k$",
    xy=(nominal[0], nominal[1]),
    xytext=(-18, 5),
    textcoords="offset points",
    color="C0",
    fontsize=10,
)
ax.annotate(
    r"$x_k+\mu_k^*$",
    xy=(selected_mean[0], selected_mean[1]),
    xytext=(7, 7),
    textcoords="offset points",
    color="C3",
    fontsize=10,
)

ax.set_xlim(*xlim)
ax.set_ylim(*ylim)
ax.set_aspect("equal")
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")
ax.legend(
    loc="upper right",
    fontsize=7.6,
    frameon=True,
    facecolor="white",
    edgecolor="0.8",
    framealpha=0.95,
)
save(fig, "ellipsoid_projection.svg")

# ---------------------------------------------------------------------------
# Step 2: exact frequency map vs its linear/quadratic Taylor approximations.
# ---------------------------------------------------------------------------
fig, (ax, axr) = plt.subplots(1, 2, figsize=(11.8, 4.8))

dg = np.linspace(-0.58, 0.58, 500)
ωp = -1.5 * ω0
exact_theta = Δt * (np.exp(-1.5 * (g0 + dg)) - ω0)
linear_theta = Δt * ωp * dg
quad_theta = linear_theta + 0.5 * Δt * ωpp * dg**2
rθ = 0.5 * Δt * ωpp * dg**2
res_exact = exact_theta - linear_theta

# Distribution of the linearized δg: mean μ_g, variance v_k^T P_k v_k.
μ_g = float(v_state @ m_state)
var_g = float(v_state @ P_state @ v_state)
Eω = np.exp(-1.5 * (g0 + μ_g) + 0.5 * 1.5**2 * var_g)
Δθ_exact_mean = Δt * (Eω - ω0)
Δθ_exact_res = Δθ_exact_mean - Δt * ωp * μ_g

for a in (ax, axr):
    a.axvspan(-sigma, sigma, color="C0", alpha=0.10, zorder=0)
    a.grid(True, color="0.92", lw=0.7)
    a.set_xlim(dg[0], dg[-1])
    a.set_xlabel(r"$\delta g=v_k^T x_k^*$")

# Left: full nonlinear frequency map.
ax.plot(
    dg,
    exact_theta,
    color="C0",
    lw=2.3,
    zorder=3,
    label=r"$\Delta t\,[\omega(g_0+\delta g)-\omega(g_0)]$",
)
ax.plot(
    dg,
    linear_theta,
    color="0.45",
    lw=1.3,
    ls=":",
    zorder=2,
    label=r"lineal: $\Delta t\,\omega'(g_0)\delta g$",
)
ax.plot(
    dg,
    quad_theta,
    color="C1",
    lw=1.6,
    ls="--",
    zorder=4,
    label=r"cuadrática (mapa real aprox.)",
)
ax.axhline(0.0, color="0.7", lw=0.8, zorder=1)
ax.axvline(0.0, color="0.7", lw=0.8, zorder=1)
ax.set_ylabel(r"corrección en $\theta$")
ax.set_title(r"Paso 2a: mapa real de $\omega$", fontsize=11)
ax.legend(loc="upper right", fontsize=7.5, frameon=False)
ax.text(
    0.02,
    0.04,
    rf"$a_{{k+1}}={g0:.4f}$" + "\n" +
    rf"$\sigma_g={sigma:.4f}$",
    transform=ax.transAxes,
    fontsize=8,
    va="bottom",
    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", alpha=0.92),
    zorder=10,
)

# Right: residual after subtracting the linear term.
axr.plot(
    dg,
    res_exact,
    color="C0",
    lw=2.3,
    zorder=3,
    label=r"$\Delta t\,[\omega(g_0+\delta g)-\omega(g_0)-\omega'(g_0)\delta g]$",
)
axr.plot(
    dg,
    rθ,
    color="C1",
    lw=2.0,
    ls="--",
    zorder=4,
    label=r"$\frac{\Delta t}{2}\omega''(g_0)\,(\delta g)^2$",
)
axr.axhline(
    Δθ_curv,
    color="C2",
    lw=1.5,
    ls="--",
    zorder=2,
    label=rf"$\frac{{\Delta t}}{{2}}\omega''(g_0)v_k^TS_kv_k={Δθ_curv:.4f}$",
)
axr.axhline(
    Δθ_exact_res,
    color="C0",
    lw=1.5,
    ls=":",
    zorder=2,
    label=rf"$\mathbb{{E}}[r_{{\rm exac}}]={Δθ_exact_res:.4f}$ (analítica)",
)
axr.set_ylabel(r"residuo de curvatura en $\theta$")
axr.set_title(r"Paso 2b: residuo exacto vs. término cuadrático", fontsize=11)
axr.legend(loc="upper center", fontsize=7.2, frameon=False)
axr.text(
    0.02,
    0.04,
    "\n".join(
        [
            rf"$\omega''(a_{{k+1}})={ωpp:.4f}$",
            rf"$v_k^T P_k v_k={var_g:.5f}$",
            rf"$v_k^T \mu_k^*={μ_g:.5f}$",
            rf"$\mathbb{{E}}[\omega]={Eω:.5f}$",
        ]
    ),
    transform=axr.transAxes,
    fontsize=8,
    va="bottom",
    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.8", alpha=0.92),
    zorder=10,
)
save(fig, "curvature_bias.svg")

# ---------------------------------------------------------------------------
# Step 3: the output is a pure theta component at k+1.
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6.8, 3.8))
values = [0.0, Δθ_curv]
labels = [r"$a$", r"$\theta$"]
ax.barh([0, 1], values, color=["0.75", "C3"], height=0.45, zorder=3)
ax.axvline(0.0, color="0.3", lw=0.9, zorder=2)
ax.set_yticks([0, 1])
ax.set_yticklabels(labels, fontsize=11)
ax.set_xlim(-0.005, 0.115)
ax.set_ylim(-0.55, 1.75)
ax.set_xlabel(r"componente de $\mu_{k+1}^*$")
ax.set_title(r"Paso 3: sesgo puramente en $\theta$", fontsize=11)
ax.grid(True, axis="x", color="0.92", lw=0.7, zorder=0)
ax.text(
    Δθ_curv + 0.004,
    1,
    rf"${Δθ_curv:.4f}$",
    va="center",
    ha="left",
    fontsize=10,
    color="C3",
)
ax.text(0.004, 0, r"$0$", va="center", ha="left", fontsize=10, color="0.4")
ax.text(
    0.98,
    0.94,
    "\n".join(
        [
            r"$\mu_{k+1,\mathrm{curv}}^*=$",
            r"$\dfrac{\Delta t\,\omega''(a_{k+1})}{2}\,(v_k^TS_kv_k)\,[0,1]^T$",
        ]
    ),
    transform=ax.transAxes,
    fontsize=9,
    ha="right",
    va="top",
    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.8", alpha=0.92),
    zorder=10,
)
save(fig, "theta_bias.svg")

print()
print(f"v_k^T S_k v_k = {sigma2:.8f}")
print(f"Δt ω''(a_(k+1))/2 * v_k^T S_k v_k = {Δθ_curv:.8f}")
