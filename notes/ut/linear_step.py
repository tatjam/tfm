#!/usr/bin/env python3
"""Monte Carlo mean locus vs first-order Jacobian locus.

Model from the notes:
    omega(a) = sqrt(1 / exp(3 a)) = exp(-3 a / 2)
    u(theta) = K sin(theta)

We consider the family of Gaussian distributions around step k whose means
satisfy ||pert(mu_k)|| = 0.1 and whose covariance is the fixed P_k below.
For each mean on that circle, we propagate a Monte Carlo sample through the
exact map and record the sample mean. The resulting locus of means is
compared with the first-order Jacobian prediction.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

from params import Δt, K, a0, θ0, mean_radius, P_k, N_MC, N_locus, seed
from plot_common import draw_flow

# Symbolic map and exact Jacobian at the nominal point.
a, θ = sp.symbols("a θ")
Δt_s, K_s = sp.symbols("Δt K")


def ω(z):
    return sp.sqrt(1 / sp.exp(3 * z))


def u(z):
    return K_s * sp.sin(z)


g = a + Δt_s * u(θ)
F = sp.Matrix([g, θ + Δt_s * ω(g)])
J_sym = F.jacobian([a, θ])
subs = {
    a: sp.nsimplify(a0),
    θ: sp.nsimplify(θ0, [sp.pi]),
    Δt_s: sp.nsimplify(Δt),
    K_s: sp.nsimplify(K),
}
J_exact = sp.simplify(J_sym.subs(subs))
J = np.array(J_exact.evalf().tolist(), dtype=float)
x_next = np.array([sp.N(expr.subs(subs), 12) for expr in F], dtype=float)
a_next, θ_next = x_next

print(f"Linearization point: (a, θ) = ({a0:g}, {θ0 / np.pi:g}π)")
print("Covariance P_k (a, θ) =")
print(P_k)
print("Jacobian J_k =")
sp.pprint(sp.N(J_exact, 8))

# Circle of initial mean perturbations, in state order (a, theta).
α = np.linspace(0.0, 2.0 * np.pi, N_locus)
m_a = mean_radius * np.cos(α)
m_θ = mean_radius * np.sin(α)
m_state = np.vstack([m_a, m_θ])

# First-order Jacobian locus: m_{k+1} = J_k m_k.
m_first = J @ m_state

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

mc_error = np.linalg.norm(m_mc - m_first, axis=0)
print(
    f"Monte Carlo vs first-order: "
    f"max = {mc_error.max():.6f}, rms = {np.sqrt(np.mean(mc_error**2)):.6f}"
)

# Single starting-locus point with the largest separation between the two
# ending loci, and its two corresponding points (no connecting line).
selected = int(np.argmax(mc_error))
print(
    f"Selected point: α = {np.degrees(α[selected]):.1f}°, "
    f"MC-first-order = {mc_error[selected]:.6f}"
)

fig, ax = plt.subplots(figsize=(7.0, 5.6))

# Absolute phase-space coordinates (x-axis theta, y-axis a).
circle_θ = θ0 + m_θ
circle_a = a0 + m_a
mc_θ = θ_next + m_mc[1]
mc_a = a_next + m_mc[0]
first_θ = θ_next + m_first[1]
first_a = a_next + m_first[0]

# 1-sigma covariance ellipse P_k at the selected point ("punto de estudio").
P_plot = P_k[np.ix_([1, 0], [1, 0])]  # (theta, a) plotting order
L_P = np.linalg.cholesky(P_plot)
ellipse_angle = np.linspace(0.0, 2.0 * np.pi, 400)
ellipse_unit = np.vstack([np.cos(ellipse_angle), np.sin(ellipse_angle)])
ellipse_pts = (
    np.array([circle_θ[selected], circle_a[selected]])[:, None] + L_P @ ellipse_unit
)

all_θ = np.concatenate([circle_θ, mc_θ, first_θ, [θ0, θ_next], ellipse_pts[0]])
all_a = np.concatenate([circle_a, mc_a, first_a, [a0, a_next], ellipse_pts[1]])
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
ax.plot(mc_θ, mc_a, color="C2", lw=2.0, label="$\mu_{k + 1}^*$ (MC)", zorder=4)

ax.plot([θ0], [a0], "o", color="C0", ms=5, zorder=5)
ax.plot([θ_next], [a_next], "o", color="C2", ms=5, zorder=5)

# Corresponding selected point on the starting locus and on both ending loci.
ax.plot(
    [circle_θ[selected]],
    [circle_a[selected]],
    "o",
    color="C3",
    ms=6.5,
    label="punto de estudio",
    zorder=6,
)
ax.plot([first_θ[selected]], [first_a[selected]], "o", color="C3", ms=6.5, zorder=6)
ax.plot([mc_θ[selected]], [mc_a[selected]], "o", color="C3", ms=6.5, zorder=6)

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
    Path(__file__).with_name("linear_step.svg"), bbox_inches="tight", pad_inches=0.05
)
