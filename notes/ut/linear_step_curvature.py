#!/usr/bin/env python3
"""Monte Carlo mean locus vs Jacobian plus the omega'' curvature bias.

Variant of linear_step.py for the same family of Gaussian distributions
around step k (mean on a circle of radius mean_radius, fixed covariance P_k).
The propagated mean is compared against

  1. the first-order Jacobian locus J_k m_k;
  2. J_k m_k plus the omega'' curvature term
     (dt * omega''(a_{k+1}) / 2) * (v_k^T S_k v_k) * [0, 1]^T,
     with S_k = P_k + m_k m_k^T and v_k = grad F^a.

Output: linear_step_curvature.svg
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from params import Δt, K, a0, θ0, mean_radius, P_k, N_MC, N_locus, seed
from plot_common import draw_flow

# Nominal image x_{k+1} = F(x_k) and Jacobian J_k at the nominal point.
a_next = a0 + Δt * K * np.sin(θ0)
θ_next = θ0 + Δt * np.exp(-1.5 * a_next)
ω_next = np.exp(-1.5 * a_next)
ωp_next = -1.5 * ω_next
ωpp_next = 2.25 * ω_next

# State order is (a, theta).
J = np.array(
    [
        [1.0, Δt * K * np.cos(θ0)],
        [Δt * ωp_next, 1.0 + Δt * ωp_next * Δt * K * np.cos(θ0)],
    ]
)
v_k = np.array([1.0, Δt * K * np.cos(θ0)])

print(f"Linearization point: (a, θ) = ({a0:g}, {θ0 / np.pi:g}π)")
print("Covariance P_k (a, θ) =")
print(P_k)
print("Jacobian J_k =")
print(J)

# Circle of initial mean perturbations, in state order (a, theta).
α = np.linspace(0.0, 2.0 * np.pi, N_locus)
m_a = mean_radius * np.cos(α)
m_θ = mean_radius * np.sin(α)
m_state = np.vstack([m_a, m_θ])

# First-order Jacobian locus: m_{k+1} = J_k m_k.
m_first = J @ m_state

# Raw second moment S_k = P_k + m_k m_k^T varies along the locus.
m_curv = np.empty_like(m_state)
for j in range(N_locus):
    m = m_state[:, j]
    S_k = P_k + np.outer(m, m)
    bias = 0.5 * Δt * ωpp_next * (v_k @ S_k @ v_k)
    m_curv[:, j] = m_first[:, j] + bias * np.array([0.0, 1.0])

# Monte Carlo locus: reuse the same normalized samples for every mean
# (common random numbers) to keep the curve smooth.
rng = np.random.default_rng(seed)
L = np.linalg.cholesky(P_k)
z = rng.standard_normal((2, N_MC))
δ = L @ z
δa, δθ = δ


def exact_map(a_in, θ_in):
    a_out = a_in + Δt * K * np.sin(θ_in)
    θ_out = θ_in + Δt * np.exp(-1.5 * a_out)
    return a_out, θ_out


m_mc = np.empty_like(m_state)
for j in range(N_locus):
    a_out, θ_out = exact_map(a0 + m_a[j] + δa, θ0 + m_θ[j] + δθ)
    m_mc[0, j] = a_out.mean() - a_next
    m_mc[1, j] = θ_out.mean() - θ_next

first_error = np.linalg.norm(m_mc - m_first, axis=0)
curv_error = np.linalg.norm(m_mc - m_curv, axis=0)
print(
    f"Monte Carlo vs first-order: "
    f"max = {first_error.max():.6f}, rms = {np.sqrt(np.mean(first_error**2)):.6f}"
)
print(
    f"Monte Carlo vs first-order + omega'' term: "
    f"max = {curv_error.max():.6f}, rms = {np.sqrt(np.mean(curv_error**2)):.6f}"
)

# Same selected starting-locus point as linear_step.py: largest separation
# between the Monte Carlo and first-order loci.
selected = int(np.argmax(first_error))
print(
    f"Selected point: α = {np.degrees(α[selected]):.1f}°, "
    f"MC-first-order = {first_error[selected]:.6f}, "
    f"MC-first-order+omega'' = {curv_error[selected]:.6f}"
)

fig, ax = plt.subplots(figsize=(7.0, 5.6))

# Absolute phase-space coordinates (x-axis theta, y-axis a).
circle_θ = θ0 + m_θ
circle_a = a0 + m_a
mc_θ = θ_next + m_mc[1]
mc_a = a_next + m_mc[0]
first_θ = θ_next + m_first[1]
first_a = a_next + m_first[0]
curv_θ = θ_next + m_curv[1]
curv_a = a_next + m_curv[0]

# 1-sigma covariance ellipse P_k at the selected point ("punto de estudio").
P_plot = P_k[np.ix_([1, 0], [1, 0])]  # (theta, a) plotting order
L_P = np.linalg.cholesky(P_plot)
ellipse_angle = np.linspace(0.0, 2.0 * np.pi, 400)
ellipse_unit = np.vstack([np.cos(ellipse_angle), np.sin(ellipse_angle)])
ellipse_pts = (
    np.array([circle_θ[selected], circle_a[selected]])[:, None] + L_P @ ellipse_unit
)

all_θ = np.concatenate(
    [circle_θ, mc_θ, first_θ, curv_θ, [θ0, θ_next], ellipse_pts[0]]
)
all_a = np.concatenate(
    [circle_a, mc_a, first_a, curv_a, [a0, a_next], ellipse_pts[1]]
)
pad_θ = 0.28 * (all_θ.max() - all_θ.min())
pad_a = 0.28 * (all_a.max() - all_a.min())
xmin, xmax = all_θ.min() - pad_θ, all_θ.max() + pad_θ
ymin, ymax = all_a.min() - pad_a, all_a.max() + pad_a

# Muted background: flow (dθ, da) = (ω(a), u(θ)).
draw_flow(ax, (xmin, xmax), (ymin, ymax), K=K)

ax.fill(circle_θ, circle_a, color="C0", alpha=0.10, zorder=1)
ax.plot(
    circle_θ,
    circle_a,
    color="C0",
    lw=1.8,
    label=f"$\\|\\mu_k^*\\|={mean_radius}$",
    zorder=2,
)
ax.plot(
    first_θ,
    first_a,
    color="C1",
    lw=1.8,
    ls="--",
    label=r"$J_k\,\mu_k^*$",
    zorder=3,
)
ax.plot(
    curv_θ,
    curv_a,
    color="C4",
    lw=1.8,
    ls="-.",
    label=r"$J_k\mu_k^*+\frac{\Delta t\,\omega''(a_{k+1})}{2}(v_k^TS_kv_k)\,[0,1]^T$",
    zorder=4,
)
ax.plot(mc_θ, mc_a, color="C2", lw=2.0, label="$\mu_{k + 1}^*$ (MC)", zorder=5)

ax.plot([θ0], [a0], "o", color="C0", ms=5, zorder=6)
ax.plot([θ_next], [a_next], "o", color="C2", ms=5, zorder=6)

# Corresponding selected point on the starting locus and on all ending loci.
ax.plot(
    [circle_θ[selected]],
    [circle_a[selected]],
    "o",
    color="C3",
    ms=6.5,
    label="punto de estudio",
    zorder=7,
)
ax.plot([first_θ[selected]], [first_a[selected]], "o", color="C3", ms=6.5, zorder=7)
ax.plot([curv_θ[selected]], [curv_a[selected]], "o", color="C3", ms=6.5, zorder=7)
ax.plot([mc_θ[selected]], [mc_a[selected]], "o", color="C3", ms=6.5, zorder=7)

ax.fill(ellipse_pts[0], ellipse_pts[1], color="C3", alpha=0.10, zorder=2)
ax.plot(
    ellipse_pts[0],
    ellipse_pts[1],
    color="C3",
    lw=1.8,
    label=r"$P_k^*$ en el punto de estudio",
    zorder=4,
)

ax.set_xlim(xmin, xmax)
ax.set_ylim(ymin, ymax)
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")
ax.set_aspect("equal")
ax.legend(loc="best", fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(
    Path(__file__).with_name("linear_step_curvature.svg"),
    bbox_inches="tight",
    pad_inches=0.05,
)
