#!/usr/bin/env python3
"""Symbolic derivation of the constants in notes/ut.typ.

State:
    x_k = (a_k, theta_k)^T,
    omega(a) = sqrt(1 / e^(3 a)) = exp(-3 a / 2),
    a_{k+1} = a_k,
    theta_{k+1} = theta_k + omega(a_k) dt.

Let (a_0, theta_0) be jointly Gaussian with mean
    mu = (mu_a, mu_theta)^T
and covariance matrix
    P = [[P_aa, P_a_theta],
         [P_a_theta, P_theta_theta]].

The example specializes this to
    mu_0 = (nu, 0)^T,
    P_0  = [[eta, 0], [0, 1/100]],
with eta and nu chosen so that e^(a_0) has mean 95 and variance 5.
"""

import sympy as sp

# ---------------------------------------------------------------------------
# 1. Moments of omega(a_0) for a jointly Gaussian state
# ---------------------------------------------------------------------------

mu_a, mu_theta = sp.symbols("mu_a mu_theta", real=True)
P_aa, P_a_theta, P_theta_theta = sp.symbols(
    "P_aa P_a_theta P_theta_theta", real=True
)
s, t = sp.symbols("s t", real=True)

# Bivariate moment-generating function of (a_0, theta_0):
# M(s, t) = E[exp(s a_0 + t theta_0)].
M = sp.exp(
    s * mu_a
    + t * mu_theta
    + (s**2 * P_aa + 2 * s * t * P_a_theta + t**2 * P_theta_theta) / 2
)

# m = E[omega(a_0)] = E[exp(-3 a_0 / 2)].
m = sp.simplify(M.subs({s: -sp.Rational(3, 2), t: 0}))

# E[a_0 omega(a_0)] = dM/ds evaluated at s = -3/2, t = 0.
E_a_omega = sp.diff(M, s).subs({s: -sp.Rational(3, 2), t: 0})
c = sp.simplify(E_a_omega - mu_a * m)

# E[theta_0 omega(a_0)] = dM/dt evaluated at s = -3/2, t = 0.
E_theta_omega = sp.diff(M, t).subs({s: -sp.Rational(3, 2), t: 0})
d = sp.simplify(E_theta_omega - mu_theta * m)

# V = Var(omega(a_0)) = E[omega(a_0)^2] - m^2.
E_omega2 = M.subs({s: -3, t: 0})
V = sp.simplify(E_omega2 - m**2)

print("For jointly Gaussian (a_0, theta_0):")
print("  m =", m)
print("  c =", c)
print("  V =", V)
print("  d =", d)
print()

# ---------------------------------------------------------------------------
# 2. Specialize to the example parameters
# ---------------------------------------------------------------------------

eta = sp.log(1 + sp.Rational(5, 95**2))
nu = sp.log(95) - eta / 2

mu0 = sp.Matrix([nu, 0])
P0 = sp.Matrix([[eta, 0], [0, sp.Rational(1, 100)]])

# Verify that a_0 ~ N(nu, eta) implies e^(a_0) has mean 95, variance 5.
E_exp_a = sp.exp(nu + eta / 2)
Var_exp_a = sp.exp(2 * nu + eta) * (sp.exp(eta) - 1)
assert sp.simplify(E_exp_a - 95) == 0
assert sp.simplify(Var_exp_a - 5) == 0

subs = {
    mu_a: mu0[0],
    mu_theta: mu0[1],
    P_aa: P0[0, 0],
    P_a_theta: P0[0, 1],
    P_theta_theta: P0[1, 1],
}

m_val = m.subs(subs)
c_val = c.subs(subs)
V_val = V.subs(subs)
d_val = d.subs(subs)

# Cauchy-Schwarz gap: V - c^2 / P_aa.
gap_val = V_val - c_val**2 / P0[0, 0]

print("Example:")
print("  eta =", eta, "=", sp.N(eta, 12))
print("  nu  =", nu, "=", sp.N(nu, 12))
print("  m   =", sp.N(m_val, 12))
print("  c   =", sp.N(c_val, 12))
print("  V   =", sp.N(V_val, 12))
print("  d   =", sp.N(d_val, 12))
print("  V - c^2/P_aa =", sp.N(gap_val, 12))
print()

# General symbolic form of the gap for Gaussian a_0:
print("General Gaussian gap V - c^2/P_aa:")
print("  gap / m^2 =", sp.simplify((V - c**2 / P_aa) / m**2))
print("  = exp(9 P_aa / 4) - 1 - 9 P_aa / 4")
x = sp.symbols("x", positive=True)
print("With x = 9 P_aa / 4: gap / m^2 = exp(x) - 1 - x")
print("  (positive for all x > 0, since e^x - 1 - x > 0)")
