#!/usr/bin/env python3
"""Local geometry at the nominal point: level lines of F^a vs phase flow."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from plot_common import draw_flow

# Parameters of the linear_step / quadratic_steps model.
Δt = 1.0
K = 0.5
a0, θ0 = 0.0, 2.8

u = lambda θ: K * np.sin(θ)
ω = lambda a: np.exp(-1.5 * a)

# State-order gradient v_k = (∂F^a/∂a, ∂F^a/∂θ) and flow vector.
v_state = np.array([1.0, Δt * K * np.cos(θ0)])
flow_state = np.array([u(θ0), ω(a0)])  # (da/dt, dθ/dt)

# Plot order is (θ, a).
v_plot = v_state[::-1]
flow_plot = flow_state[::-1]
# Hamiltonian gradient in plot order (θ, a): (V'(θ), H_0'(a)) = (-u, ω).
gradH_plot = np.array([-u(θ0), ω(a0)])

print(f"v_k (a,θ) = {v_state}")
print(f"flow (a,θ) = {flow_state}")
print(f"v_k^T flow = {v_state @ flow_state:.6f}")

# Short flow trajectory through the nominal point (RK4).
def flow_rhs(state):
    θ, a = state
    return np.array([ω(a), u(θ)])


def integrate_flow(center, t_span, n=400):
    t = np.linspace(t_span[0], t_span[1], n)
    dt = t[1] - t[0]
    out = np.empty((n, 2))
    out[0] = center
    for i in range(n - 1):
        y = out[i]
        k1 = flow_rhs(y)
        k2 = flow_rhs(y + 0.5 * dt * k1)
        k3 = flow_rhs(y + 0.5 * dt * k2)
        k4 = flow_rhs(y + dt * k3)
        out[i + 1] = y + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    return out


nominal = np.array([θ0, a0])
traj = integrate_flow(nominal, (-0.17, 0.17))

xlim = (2.61, 3.05)
ylim = (-0.21, 0.21)

fig, ax = plt.subplots(figsize=(7.6, 5.4))
draw_flow(ax, xlim, ylim, K=K, nx=12, ny=9)

# Constant-F^a line through the nominal point: δa + Δt u'(θ_k) δθ = 0.
slope = -v_plot[0]  # da/dθ in plot coords = -Δt u'(θ_k)
xx = np.linspace(xlim[0], xlim[1], 2)
ax.plot(
    xx,
    a0 + slope * (xx - θ0),
    color="C2",
    lw=2.0,
    ls="--",
    zorder=3,
    label=r"$F^a=$ cte (nivel de $F^a$)",
)

# Flow trajectory through the nominal point.
ax.plot(
    traj[:, 0],
    traj[:, 1],
    color="0.35",
    lw=1.8,
    zorder=3,
    label="línea de flujo",
)

# Helper to draw a vector with fixed display length.
def unit(vec):
    return vec / np.linalg.norm(vec)


# Flow tangent drawn as the sum of a horizontal drift and a vertical kick.
L_drift = 0.21
drift_vec = np.array([L_drift, 0.0])
kick_vec = np.array([0.0, L_drift * u(θ0) / ω(a0)])
flow_vec = drift_vec + kick_vec

ax.annotate(
    "",
    xy=nominal + flow_vec,
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="0.25", lw=2.0),
    zorder=6,
)
ax.annotate(
    "",
    xy=nominal + drift_vec,
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="C0", lw=1.7),
    zorder=5,
)
ax.annotate(
    "",
    xy=nominal + kick_vec,
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="C3", lw=1.7),
    zorder=5,
)
# Parallelogram completing the sum of the two split-step vectors.
ax.plot(
    [nominal[0] + drift_vec[0], (nominal + flow_vec)[0],
     (nominal + kick_vec)[0]],
    [nominal[1], (nominal + flow_vec)[1], nominal[1]],
    color="0.55",
    lw=0.9,
    ls=":",
    zorder=4,
)

# Covector v_k.
L = 0.155
ax.annotate(
    "",
    xy=nominal + L * unit(v_plot),
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="C1", lw=2.2),
    zorder=6,
)
# Hamiltonian gradient, normal to the flow.
ax.annotate(
    "",
    xy=nominal + L * unit(gradH_plot),
    xytext=nominal,
    arrowprops=dict(arrowstyle="-|>", color="C4", lw=1.7, ls="--"),
    zorder=5,
)

# Right-angle marker between v_k and the constant-F^a line.
t_line = unit(np.array([1.0, slope]))  # tangent to F^a = cte
n_line = unit(v_plot)
s = 0.024
corner = nominal + s * t_line
p1 = corner
p2 = corner + s * n_line
p3 = nominal + s * n_line
ax.plot(
    [p1[0], p2[0], p3[0]],
    [p1[1], p2[1], p3[1]],
    color="C1",
    lw=1.2,
    zorder=4,
)

# Labels near arrow tips.
ax.text(
    *(nominal + flow_vec + np.array([0.003, 0.012])),
    r"$\dot x_k$ (flujo)",
    color="0.25",
    fontsize=9,
)
ax.text(
    *(nominal + drift_vec * 0.55 + np.array([0.0, -0.028])),
    r"flujo: $\dot\theta=\omega(a_k)$",
    color="C0",
    fontsize=8,
)
ax.text(
    *(nominal + kick_vec + np.array([0.008, 0.0])),
    r"kick: $\dot a=u(\theta_k)$",
    color="C3",
    fontsize=8,
    ha="left",
    va="center",
)
ax.text(
    *(nominal + L * unit(v_plot) + np.array([-0.060, 0.025])),
    r"$v_k$",
    color="C1",
    fontsize=11,
)
ax.text(
    *(nominal + L * unit(gradH_plot) + np.array([0.01, 0.005])),
    r"$\nabla H$ (normal al flujo)",
    color="C4",
    fontsize=8,
)

ax.plot(nominal[0], nominal[1], "o", color="C0", ms=5, zorder=7)
ax.text(nominal[0] - 0.012, nominal[1] + 0.012, r"$x_k$", color="C0", fontsize=10)

ax.text(
    0.02,
    0.03,
    "\n".join(
        [
            r"$v_k=(1,\;\Delta t\,u'(\theta_k))=(1,-0.4711)$",
            r"$\dot x_k=(u(\theta_k),\omega(a_k))=(0.1675,1)$",
            rf"$v_k^T\dot x_k={v_state @ flow_state:.4f}\neq0$",
        ]
    ),
    transform=ax.transAxes,
    fontsize=8,
    va="bottom",
    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="0.8", alpha=0.92),
    zorder=10,
)

ax.set_xlim(*xlim)
ax.set_ylim(*ylim)
ax.set_aspect("equal")
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")
ax.set_title(r"$v_k$ es normal a $F^a=$ cte, no al flujo", fontsize=11)
ax.legend(loc="upper right", fontsize=8, frameon=False)

out = Path(__file__).with_name("flow_geometry.svg")
fig.tight_layout()
fig.savefig(out, bbox_inches="tight", pad_inches=0.05)
print(f"Wrote {out}")
