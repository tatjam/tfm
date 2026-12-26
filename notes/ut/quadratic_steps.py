#!/usr/bin/env python3
"""Step-by-step figures for the quadratic terms in notes/ut.typ.

Uses the selected distribution from linear_step.py (index 79, alpha ~ 158 deg).

Outputs:
    ellipsoid_projection.svg  -- first figure: S_k projected by v_k
    curvature_bias.svg        -- second figure: curvature of omega -> mean bias
    theta_bias.svg            -- third figure: pure theta component at k+1
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from plot_common import draw_flow

# Parameters shared with linear_step.py.
Δt = 1.0
K = 0.5
a0, θ0 = 0.0, 2.8
P_state = np.array([[0.1, 0.05], [0.05, 0.1]])

# Selected mean perturbation from linear_step.py (state order (a, theta)).
m_state = np.array([-0.09271838545667874, 0.037460659341591])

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
draw_flow(ax, xlim, ylim, K=K)

nominal = np.array([θ0, a0])
selected_mean = nominal + m_plot

ell_P = ellipse_points(selected_mean, P_plot)
ell_S = ellipse_points(nominal, S_plot)

ax.fill(ell_P[0], ell_P[1], color="C3", alpha=0.10, zorder=1)
ax.plot(
    ell_P[0],
    ell_P[1],
    color="C3",
    lw=1.8,
    zorder=3,
    label=r"$P_k^*$ (centrada en $x_k+\mu_k^*$)",
)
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
θ_grid = np.linspace(xlim[0], xlim[1], 400)

# Exact level curves of F^a = a + Δt K sin(θ): a = F^a - Δt K sin(θ).
for i, offset in enumerate((-0.2, 0.0, 0.2)):
    level_curve = g0 + offset - Δt * K * np.sin(θ_grid)
    ax.plot(
        θ_grid,
        level_curve,
        color="C2",
        lw=1.2,
        alpha=0.8,
        zorder=1.5,
        label=r"niveles de $F^a$" if i == 1 else None,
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

# Tangent to the exact F^a level curve at x_k, and normal v_k.
normal = v_plot / np.linalg.norm(v_plot)
tangent_plot = np.array([1.0, slope])
tangent_unit = tangent_plot / np.linalg.norm(tangent_plot)
tangent_len = 0.25
ax.annotate(
    "",
    xy=nominal + tangent_len * tangent_unit,
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="C2", lw=2.0),
    zorder=6,
)
ax.text(
    *(nominal + tangent_len * tangent_unit + np.array([-0.035, 0.025])),
    r"$t_k$",
    color="C2",
    fontsize=11,
    zorder=7,
    bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85),
)

arrow_len = 0.24
ax.annotate(
    "",
    xy=nominal + arrow_len * normal,
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="C1", lw=2.2),
    zorder=6,
)
ax.text(
    nominal[0] + arrow_len * normal[0] - 0.10,
    nominal[1] + arrow_len * normal[1] + 0.035,
    r"$v_k$",
    color="C1",
    fontsize=12,
    ha="center",
    zorder=7,
    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85),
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
    xytext=(-13, 10),
    textcoords="offset points",
    color="C0",
    fontsize=10,
)
ax.annotate(
    r"$x_k+\mu_k^*$",
    xy=(selected_mean[0], selected_mean[1]),
    xytext=(12, 9),
    textcoords="offset points",
    color="C3",
    fontsize=10,
)

ax.text(
    0.02,
    0.03,
    "\n".join(
        [
            rf"$v_k=(1,\;\Delta t\,u'(\theta_k))=({v_state[0]:.3f},\;{v_state[1]:.3f})$",
            rf"$v_k^T S_k v_k={sigma2:.5f}$",
            rf"$\sqrt{{v_k^T S_k v_k}}={sigma:.4f}$",
            rf"$v_k^T\,\mu_k^*={float(v_state @ m_state):.5f}$",
            rf"$v_k^T t_k={float(v_state @ np.array([-Δt * K * np.cos(θ0), 1.0])):.1e}$",
        ]
    ),
    transform=ax.transAxes,
    fontsize=8,
    va="bottom",
    ha="left",
    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.8", alpha=0.92),
    zorder=10,
)

ax.set_xlim(*xlim)
ax.set_ylim(*ylim)
ax.set_aspect("equal")
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")
ax.set_title(
    r"Paso 1: proyección del elipsoide $S_k$ por el covector $v_k$", fontsize=11
)
ax.legend(loc="upper right", fontsize=7.6, frameon=False)
save(fig, "ellipsoid_projection.svg")

# ---------------------------------------------------------------------------
# Step 2: curvature of omega converts E[(v_k^T pert(x_k))^2] into a mean bias.
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(6.8, 4.8))
dg = np.linspace(-0.58, 0.58, 400)
rθ = 0.5 * Δt * ωpp * dg**2

ax.axvspan(-sigma, sigma, color="C0", alpha=0.12, zorder=0)
ax.plot(
    dg,
    rθ,
    color="C1",
    lw=2.3,
    zorder=3,
    label=r"$\frac{\Delta t}{2}\omega''(a_{k+1})\,(\delta g)^2$",
)
ax.axhline(
    Δθ_curv,
    color="C2",
    lw=1.5,
    ls="--",
    zorder=2,
    label=r"$\frac{\Delta t}{2}\omega''(a_{k+1})\,v_k^TS_kv_k$",
)
ax.annotate(
    "",
    xy=(0.0, Δθ_curv),
    xytext=(0.0, 0.0),
    arrowprops=dict(arrowstyle="<->", color="0.25", lw=1.5),
    zorder=5,
)
ax.text(
    0.045,
    0.50 * Δθ_curv,
    rf"$\Delta\theta_{{\rm curv}}={Δθ_curv:.4f}$",
    fontsize=9,
    color="0.2",
    va="center",
    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.88),
)
ax.text(
    0.02,
    0.04,
    "\n".join(
        [
            rf"$a_{{k+1}}=F^a(a_k,\theta_k)={g0:.4f}$",
            rf"$\omega''(a_{{k+1}})={ωpp:.4f}$",
            rf"$\sigma_g=\sqrt{{v_k^TS_kv_k}}={sigma:.4f}$",
            r"$\mathbb{E}[(\delta g)^2]=v_k^TS_kv_k$",
        ]
    ),
    transform=ax.transAxes,
    fontsize=8,
    va="bottom",
    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.8", alpha=0.92),
    zorder=10,
)

ax.set_xlim(dg[0], dg[-1])
ax.set_ylim(0.0, 0.36)
ax.set_xlabel(r"$\delta g=v_k^T x_k^*$")
ax.set_ylabel(r"corrección en $\theta$")
ax.set_title(
    r"Paso 2: la curvatura de $\omega$ sesga la media de $\theta$", fontsize=11
)
ax.grid(True, color="0.92", lw=0.7)
ax.legend(loc="upper center", fontsize=8, frameon=False)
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
