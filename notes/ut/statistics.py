#!/usr/bin/env python3
"""Symbolic working script for "Estadísticas de la perturbación" in notes/ut.typ.

Kick-drift map (nominal trajectory):

    g = a_{k+1} = a_k + dt K sin(θ_k)
    F^a(a, θ)   = a + dt K sin(θ)
    F^θ(a, θ)   = θ + dt ω(a + dt K sin(θ))

Notation used below:

    da      = pert(a_k)
    dtheta  = pert(θ_k)
    m_a     = pert(μ_k)^(a)      = E[da]
    m_theta = pert(μ_k)^(θ)      = E[dtheta]
    P_aa, P_a_theta, P_theta_theta = entries of pert(P_k)

The script evolves together with the notes.  Sections:

    1. Taylor expansion of pert(x_{k+1}) around the nominal trajectory.
    2. Mean E[pert(x_{k+1})], using E[da_i da_j] = P_ij + m_i m_j.
    3. Covariance to linear order J_k pert(P_k) J_k'.
"""

import sympy as sp


def clean_derivatives(expr):
    """Replace SymPy's Subs(Derivative(ω(...))) by ω'(g), ω''(g)."""
    replacements = {}
    for sub in expr.atoms(sp.Subs):
        count = getattr(sub.expr, "derivative_count", 0)
        if count == 1:
            repl = sp.Symbol("omega'(g)")
        elif count == 2:
            repl = sp.Symbol("omega''(g)")
        else:
            repl = sp.Symbol(f"omega^({count})(g)")
        replacements[sub] = repl
    return sp.simplify(expr.xreplace(replacements))


def taylor_terms(F_expr, variables, delta):
    """Return gradient, Hessian, linear and quadratic terms of F_expr."""
    grad = sp.Matrix([sp.diff(F_expr, v) for v in variables]).applyfunc(
        clean_derivatives
    )
    H = sp.Matrix(
        [[sp.diff(F_expr, v1, v2) for v2 in variables] for v1 in variables]
    ).applyfunc(clean_derivatives)
    linear = clean_derivatives((grad.T * delta)[0])
    quadratic = clean_derivatives(
        sp.Rational(1, 2) * (delta.T * H * delta)[0]
    )
    return grad, H, sp.expand(linear), sp.expand(quadratic)


def main():
    a, theta, dt, K = sp.symbols("a theta dt K", real=True)
    da, dtheta = sp.symbols("da dθ", real=True)
    m_a, m_theta = sp.symbols("m_a m_θ", real=True)
    P_aa, P_a_theta, P_theta_theta = sp.symbols(
        "P_aa P_aθ P_θθ", real=True
    )
    omega = sp.Function("omega")

    variables = (a, theta)
    delta = sp.Matrix([da, dtheta])

    g = a + dt * K * sp.sin(theta)
    F_a = a + dt * K * sp.sin(theta)
    F_theta = theta + dt * omega(g)

    # ------------------------------------------------------------------
    # 1. Taylor expansion around the nominal trajectory
    # ------------------------------------------------------------------
    grad_a, H_a, linear_a, Q_a = taylor_terms(F_a, variables, delta)
    grad_theta, H_theta, linear_theta, Q_theta = taylor_terms(
        F_theta, variables, delta
    )

    J = sp.Matrix.vstack(grad_a.T, grad_theta.T)

    print("1. Taylor expansion around the nominal trajectory")
    print("--------------------------------------------------")
    print("g = a_{k+1} =", g)
    print()
    print("J_k =")
    sp.pprint(J)
    print("det(J_k) =", sp.simplify(J.det()))
    print()
    print("H_a =")
    sp.pprint(H_a)
    print("H_theta =")
    sp.pprint(H_theta)
    print()
    print("Linear part of pert(a_{k+1}):")
    print(" ", linear_a)
    print("Quadratic part Q_a:")
    print(" ", Q_a)
    print()
    print("Linear part of pert(theta_{k+1}):")
    print(" ", linear_theta)
    print("Quadratic part Q_theta:")
    print(" ", Q_theta)
    print()

    # ------------------------------------------------------------------
    # 2. Mean of the propagated perturbation
    # ------------------------------------------------------------------
    # Definition of covariance:
    #   E[da^2]              = P_aa            + m_a^2
    #   E[da*dtheta]         = P_a_theta       + m_a*m_theta
    #   E[dtheta^2]          = P_theta_theta   + m_theta^2
    second_moment_substitution = {
        da**2: P_aa + m_a**2,
        da * dtheta: P_a_theta + m_a * m_theta,
        dtheta**2: P_theta_theta + m_theta**2,
    }

    def expect_quadratic(expr):
        return sp.expand(sp.expand(expr).subs(second_moment_substitution))

    E_Q_a = expect_quadratic(Q_a)
    E_Q_theta = expect_quadratic(Q_theta)

    mvec = sp.Matrix([m_a, m_theta])
    E_Q = sp.Matrix([E_Q_a, E_Q_theta])
    mean_next = sp.expand(J * mvec + E_Q)

    print("2. Mean of the propagated perturbation")
    print("---------------------------------------")
    print("E[Q_a]     =", E_Q_a)
    print("E[Q_theta] =", E_Q_theta)
    print()
    print("m_{k+1,a}     =", mean_next[0])
    print("m_{k+1,theta} =", mean_next[1])
    print()

    # ------------------------------------------------------------------
    # 3. Covariance to linear order
    # ------------------------------------------------------------------
    Pmat = sp.Matrix(
        [
            [P_aa, P_a_theta],
            [P_a_theta, P_theta_theta],
        ]
    )
    cov_linear = sp.expand(J * Pmat * J.T)

    print("3. Covariance to linear order")
    print("-----------------------------")
    print("pert(P_{k+1}) = J_k pert(P_k) J_k' + O(E[|pert(x_k)|^3])")
    print()
    print("P_{k+1,aa}    =", cov_linear[0, 0])
    print("P_{k+1,aθ}    =", cov_linear[0, 1])
    print("P_{k+1,θθ}    =", cov_linear[1, 1])
    print()

    # Future step once third and fourth moments are written in the notes:
    # keep Q_k in pert(x_{k+1}) and compute the covariance from
    # E[pert(x_{k+1}) pert(x_{k+1})'] - E[pert(x_{k+1})] E[pert(x_{k+1})]'.


if __name__ == "__main__":
    main()
