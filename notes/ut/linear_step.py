#!/usr/bin/env python3
"""Evaluate the one-step Jacobian and plot its action on a circle.

Model from the notes:
    omega(a) = sqrt(1 / exp(3 a)) = exp(-3 a / 2)
    u(theta) = K sin(theta)

The linearization point is (a, theta) = (1, pi/2), an extremum of u where
u' = 0 and u'' != 0.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

# Model and visualization parameters.
Δt = 1.0
K = 0.05
a0, θ0 = 1.0, np.pi / 2
r = 0.4

# Symbolic map and its exact Jacobian.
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
J_num = sp.N(J_exact, 8)

print(f"Linearization point: (a, θ) = ({a0:g}, π/2)")
print("J_k =")
sp.pprint(J_num)
print("det(J_k) =")
sp.pprint(sp.simplify(J_exact.det()))

# Numeric next nominal point and Jacobian.
J = np.array(J_exact.evalf().tolist(), dtype=float)
x_next = np.array([sp.N(expr.subs(subs), 12) for expr in F], dtype=float)
a_next, θ_next = x_next

# Circle at the linearization point and its image under the affine linearized map.
φ = np.linspace(0, 2 * np.pi, 400)
δa = r * np.cos(φ)
δθ = r * np.sin(φ)
δ_next = J @ np.vstack([δa, δθ])

circle_θ = θ0 + δθ
circle_a = a0 + δa

# Image under the affine linearized map.
image_θ = θ_next + δ_next[1]
image_a = a_next + δ_next[0]

# Image of the same sampled circle under the exact nonlinear map.
F_num = sp.lambdify((a, θ, Δt_s, K_s), F, modules="numpy")
exact_next = np.asarray(F_num(circle_a, circle_θ, Δt, K)).reshape(2, -1)
exact_a, exact_θ = exact_next
print(
    "max |exact - linear| =",
    f"{np.max(np.hypot(exact_a - image_a, exact_θ - image_θ)):.3e}",
)

fig, ax = plt.subplots(figsize=(6.5, 5.2))

# Bounds covering both the original circle and its linearized image.
all_θ = np.concatenate([circle_θ, image_θ, exact_θ, [θ0, θ_next]])
all_a = np.concatenate([circle_a, image_a, exact_a, [a0, a_next]])
pad_θ = 0.25 * (all_θ.max() - all_θ.min())
pad_a = 0.25 * (all_a.max() - all_a.min())
xmin, xmax = all_θ.min() - pad_θ, all_θ.max() + pad_θ
ymin, ymax = all_a.min() - pad_a, all_a.max() + pad_a

# Muted background: (dθ, da) = (ω(a), u(θ)).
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

# Initial circle and its image under the linearized step.
ax.fill(circle_θ, circle_a, color="C0", alpha=0.10, zorder=1)
ax.plot(circle_θ, circle_a, color="C0", lw=1.8,
        label=r"circle around $x_k^*$", zorder=2)
ax.fill(image_θ, image_a, color="C1", alpha=0.10, zorder=1)
ax.plot(image_θ, image_a, color="C1", lw=1.6, ls="--",
        label=r"linearized image under $J_k$ around $x_{k+1}^*$", zorder=2)
ax.plot(exact_θ, exact_a, color="C2", lw=1.8,
        label="exact map image (sampled circle)", zorder=3)

# Nominal points and their linearized displacement.
ax.plot([θ0], [a0], "o", color="C0", ms=6, zorder=3)
ax.plot([θ_next], [a_next], "o", color="C1", ms=6, zorder=3)
ax.annotate(
    "",
    xy=(θ_next, a_next),
    xytext=(θ0, a0),
    arrowprops=dict(arrowstyle="->", color="0.35", lw=1.2, ls="--"),
    zorder=3,
)

ax.set_xlim(xmin, xmax)
ax.set_ylim(ymin, ymax)
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$a$")
ax.set_aspect("equal")
ax.legend(loc="best", fontsize=8, frameon=False)
fig.tight_layout()
fig.savefig(Path(__file__).with_name("linear_step.svg"))
