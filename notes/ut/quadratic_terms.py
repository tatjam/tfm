#!/usr/bin/env python3
"""Split the quadratic correction for one point on the circle.

At the linearization point (a, theta) = (1, pi/2), the quadratic terms of
the map split into a kick-curvature term and a frequency-curvature term:

    Q_kick = (dt u''(theta_k) / 2) dtheta^2 * (1, dt omega'(g))
    Q_freq = (dt omega''(g) / 2) (da + dt u'(theta_k) dtheta)^2 * (0, 1)

Choose one point on the circle so both terms are nonzero, and pick its
angle so that their magnitudes are comparable.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

# Same model and visualization parameters as linear_step.py.
Δt = 1.0
K = 0.05
a0, θ0 = 1.0, np.pi / 2
r = 0.4

# Symbolic map.
a, θ = sp.symbols("a θ")
Δt_s, K_s = sp.symbols("Δt K")


def ω(z):
    return sp.sqrt(1 / sp.exp(3 * z))


def u(z):
    return K_s * sp.sin(z)


g = a + Δt_s * u(θ)
F = sp.Matrix([g, θ + Δt_s * ω(g)])
J_sym = F.jacobian([a, θ])
subs = {a: sp.nsimplify(a0), θ: sp.pi / 2, Δt_s: sp.nsimplify(Δt), K_s: sp.nsimplify(K)}
J_exact = sp.simplify(J_sym.subs(subs))
J = np.array(J_exact.evalf().tolist(), dtype=float)
x_next = np.array([sp.N(expr.subs(subs), 12) for expr in F], dtype=float)
a_next, θ_next = x_next

# Derivatives at the linearization point.
z = sp.symbols("z")
u_p_expr = sp.diff(u(z), z)
u_pp_expr = sp.diff(u(z), z, 2)
ω_1 = sp.diff(ω(z), z)
ω_2 = sp.diff(ω(z), z, 2)
u_p = float(sp.simplify(u_p_expr.subs(z, θ).subs(subs)))
u_pp = float(sp.simplify(u_pp_expr.subs(z, θ).subs(subs)))
ω_p_g = float(sp.simplify(ω_1.subs(z, g).subs(subs)))
ω_pp_g = float(sp.simplify(ω_2.subs(z, g).subs(subs)))

print("Linearization point: (a, θ) = ({:g}, π/2)".format(a0))
print("J_k =")
sp.pprint(sp.N(J_exact, 8))
print(f"u'(π/2) = {u_p:.6f}, u'' = {u_pp:.6f}")
print(f"ω(g) = {sp.N(ω(g).subs(subs), 8)}, "
      f"ω'(g) = {ω_p_g:.6f}, ω''(g) = {ω_pp_g:.6f}")

# Choose one point on the circle. The angle makes |Q_kick| and |Q_freq|
# comparable; for u'=0, |Q_kick| ~ |u''| dtheta^2 and |Q_freq| ~ ω'' da^2.
φ = np.arctan(np.sqrt(abs(ω_pp_g) / abs(u_pp)))
δa = r * np.cos(φ)
δθ = r * np.sin(φ)
print(f"Selected point: φ = {np.degrees(φ):.2f}°, "
      f"(δa, δθ) = ({δa:.6f}, {δθ:.6f})")

# Exact image and affine-linearized image.
F_num = sp.lambdify((a, θ, Δt_s, K_s), F, modules="numpy")
exact = np.asarray(
    F_num(np.array([a0 + δa]), np.array([θ0 + δθ]), Δt, K)
).reshape(2)
x_lin = x_next + J @ np.array([δa, δθ])
residual = exact - x_lin

# The two quadratic terms, in state order (a, θ).
kick_direction = np.array([1.0, Δt * ω_p_g])
linear_drift_argument = δa + Δt * u_p * δθ
Q_kick = (Δt * u_pp / 2.0) * δθ**2 * kick_direction
Q_freq = (
    (Δt * ω_pp_g / 2.0)
    * linear_drift_argument**2
    * np.array([0.0, 1.0])
)
quadratic_sum = Q_kick + Q_freq
higher_order = residual - quadratic_sum

print("Q_kick (a, θ) =", Q_kick)
print("Q_freq (a, θ) =", Q_freq)
print("Q_kick + Q_freq (a, θ) =", quadratic_sum)
print("exact residual F(x) - F_lin(x) (a, θ) =", residual)
print("higher-order remainder (a, θ) =", higher_order)
print(f"|Q_kick| = {np.linalg.norm(Q_kick):.6f}, "
      f"|Q_freq| = {np.linalg.norm(Q_freq):.6f}")

# Figure: left = context on the circle; right = zoomed decomposition.
fig, (ax, axz) = plt.subplots(
    1, 2, figsize=(11.0, 5.2), gridspec_kw={"width_ratios": [1.15, 1.0]}
)

# Left panel: circle, selected point, and muted flow background.
circle_φ = np.linspace(0, 2 * np.pi, 400)
circle_θ = θ0 + r * np.sin(circle_φ)
circle_a = a0 + r * np.cos(circle_φ)
pt_θ = θ0 + δθ
pt_a = a0 + δa
lin_θ = x_lin[1]
lin_a = x_lin[0]

all_θ = np.concatenate([circle_θ, [pt_θ, lin_θ, θ_next]])
all_a = np.concatenate([circle_a, [pt_a, lin_a, a_next]])
pad_θ = 0.22 * (all_θ.max() - all_θ.min())
pad_a = 0.22 * (all_a.max() - all_a.min())
xmin, xmax = all_θ.min() - pad_θ, all_θ.max() + pad_θ
ymin, ymax = all_a.min() - pad_a, all_a.max() + pad_a

TG, AG = np.meshgrid(
    np.linspace(xmin, xmax, 14),
    np.linspace(ymin, ymax, 10),
)
ax.quiver(
    TG,
    AG,
    np.exp(-1.5 * AG),
    K * np.sin(TG),
    color="0.8",
    alpha=0.8,
    angles="xy",
    scale_units="xy",
    scale=2.5,
    width=0.004,
    pivot="mid",
    zorder=0,
)
ax.fill(circle_θ, circle_a, color="C0", alpha=0.10, zorder=1)
ax.plot(circle_θ, circle_a, color="C0", lw=1.8,
        label=r"circle around $x_k^*$", zorder=2)
ax.plot([pt_θ], [pt_a], "*", color="C3", ms=13,
        label=r"selected point $x_k^*+\delta x$", zorder=4)
ax.plot([lin_θ], [lin_a], "o", color="C1", ms=6,
        label=r"$F_{\rm lin}(x)$", zorder=4)
ax.annotate(
    "",
    xy=(lin_θ, lin_a),
    xytext=(pt_θ, pt_a),
    arrowprops=dict(arrowstyle="->", color="0.35", lw=1.2, ls="--"),
    zorder=3,
)
ax.set_xlim(xmin, xmax)
ax.set_ylim(ymin, ymax)
ax.set_aspect("equal")
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")
ax.set_title("One point on the circle", fontsize=11)
ax.legend(loc="best", fontsize=8, frameon=False)

# Right panel: quadratic corrections relative to the linearized image.
# Convert state order (a, θ) to plot order (θ, a).
def plot_vec(v_state):
    return np.array([v_state[1], v_state[0]])


qk = plot_vec(Q_kick)
qf = plot_vec(Q_freq)
qs = plot_vec(quadratic_sum)
rr = plot_vec(residual)

axz.axhline(0, color="0.75", lw=0.8, ls=":", zorder=0)
axz.axvline(0, color="0.75", lw=0.8, ls=":", zorder=0)


def arrow(origin, vec, color, lw=1.8, ls="-", scale=10):
    axz.annotate(
        "",
        xy=(origin[0] + vec[0], origin[1] + vec[1]),
        xytext=origin,
        arrowprops=dict(
            arrowstyle="-|>",
            color=color,
            lw=lw,
            ls=ls,
            mutation_scale=scale,
            shrinkA=0,
            shrinkB=0,
        ),
        zorder=3,
    )


arrow(np.zeros(2), qk, "C2", lw=2.0)
arrow(np.zeros(2), qf, "C1", lw=2.0)
arrow(np.zeros(2), qs, "C0", lw=1.3, ls="--", scale=9)

# Exact residual is just slightly off the quadratic sum.
axz.plot([rr[0]], [rr[1]], marker="x", color="C3", ms=7, mew=2.0,
         label=r"exact $F(x)-F_{\rm lin}(x)$", zorder=5)
axz.plot([0], [0], "o", color="0.25", ms=5, zorder=4)

# Labels near tips.
axz.text(qf[0] * 0.52, qf[1] + 0.00028, r"$Q_{\rm freq}$", color="C1",
         fontsize=9, ha="center", va="bottom")
axz.text(qk[0] + 0.00018, qk[1] * 0.55, r"$Q_{\rm kick}$", color="C2",
         fontsize=9, ha="left", va="center")
axz.text(qs[0] * 0.62 + 0.00018, qs[1] * 0.75, r"$Q_{\rm kick}+Q_{\rm freq}$",
         color="C0", fontsize=8, ha="left", va="center")
axz.text(rr[0] + 0.00015, rr[1] - 0.00018, "exact", color="C3",
         fontsize=8, ha="left", va="top")
axz.text(0.0, -0.00025, r"$F_{\rm lin}(x)$", color="0.25", fontsize=8,
         ha="center", va="top")

# Limits with small cushion.
allq = np.vstack([qk, qf, qs, rr, np.zeros(2)])
xminz, xmaxz = allq[:, 0].min(), allq[:, 0].max()
yminz, ymaxz = allq[:, 1].min(), allq[:, 1].max()
px = 0.20 * (xmaxz - xminz)
py = 0.25 * (ymaxz - yminz)
axz.set_xlim(xminz - px, xmaxz + px)
axz.set_ylim(yminz - py, ymaxz + py)
axz.set_aspect("equal")
axz.set_xlabel(r"$\theta-F_{\rm lin,\theta}(x)$")
axz.set_ylabel(r"$a-F_{\rm lin,a}(x)$")
axz.set_title("Quadratic decomposition (zoomed)", fontsize=11)
axz.grid(True, color="0.92", lw=0.7)
axz.legend(loc="lower right", fontsize=8, frameon=False)

fig.tight_layout()
fig.savefig(Path(__file__).with_name("quadratic_terms.svg"))
