#!/usr/bin/env python3
"""Symbolic working script for "Estadísticas de la perturbación" in notes/ut.typ.

The Taylor expansion around the nominal trajectory is provided by
`taylor_expansion.py`.  This script uses it to expand the mean and covariance.

Notation used below:

    δa      = pert(a_k)
    δθ      = pert(θ_k)
    m_a     = pert(μ_k)^(a)      = E[δa]
    m_θ     = pert(μ_k)^(θ)      = E[δθ]
    P_aa, P_aθ, P_θθ = entries of pert(P_k)

Sections:

    1. Mean E[pert(x_{k+1})], using E[δ_i δ_j] = P_ij + m_i m_j.
    2. Covariance to linear order J_k pert(P_k) J_k'.
"""

import sympy as sp

from taylor_expansion import build_system


def main():
    system = build_system()

    θ = system["θ"]
    Δt = system["Δt"]
    K = system["K"]
    δa = system["δa"]
    δθ = system["δθ"]
    J = system["J"]
    H_a = system["H_a"]
    H_θ = system["H_θ"]
    Q_a = system["Q_a"]
    Q_θ = system["Q_θ"]

    m_a, m_θ = sp.symbols("m_a m_θ", real=True)
    P_aa, P_aθ, P_θθ = sp.symbols("P_aa P_aθ P_θθ", real=True)
    Pmat = sp.Matrix([[P_aa, P_aθ], [P_aθ, P_θθ]])

    # ------------------------------------------------------------------
    # 1. Mean of the propagated perturbation
    # ------------------------------------------------------------------
    # Definition of covariance:
    #   E[δa^2]      = P_aa  + m_a^2
    #   E[δa δθ]     = P_aθ  + m_a m_θ
    #   E[δθ^2]      = P_θθ  + m_θ^2
    second_moment_substitution = {
        δa**2: P_aa + m_a**2,
        δa * δθ: P_aθ + m_a * m_θ,
        δθ**2: P_θθ + m_θ**2,
    }

    def expect_quadratic(expr):
        return sp.expand(sp.expand(expr).subs(second_moment_substitution))

    E_Q_a = expect_quadratic(Q_a)
    E_Q_θ = expect_quadratic(Q_θ)

    mvec = sp.Matrix([m_a, m_θ])
    E_Q = sp.Matrix([E_Q_a, E_Q_θ])
    mean_next = sp.expand(J * mvec + E_Q)

    # Compact form using the raw second moment S_k = P_k + m_k m_k^T
    # and Hessian contractions tr(H_i S_k).
    α_k = sp.Symbol("α_k", real=True)
    ωp, ωpp = sp.symbols("ω'(g) ω''(g)")

    α_def = sp.diff(system["g"], θ)
    S_explicit = Pmat + mvec * mvec.T
    S_k = sp.MatrixSymbol("S_k", 2, 2)
    H_a_sym = sp.MatrixSymbol("H_a", 2, 2)
    H_θ_sym = sp.MatrixSymbol("H_θ", 2, 2)

    J_sym = sp.Matrix([[1, α_k], [Δt * ωp, 1 + α_k * Δt * ωp]])
    mean_neat = J_sym * mvec + sp.Rational(1, 2) * sp.Matrix(
        [sp.trace(H_a_sym * S_k), sp.trace(H_θ_sym * S_k)]
    )

    neat_substitution = {
        α_k: α_def,
        S_k: S_explicit,
        H_a_sym: H_a,
        H_θ_sym: H_θ,
    }
    assert (
        sp.simplify(
            sp.expand(mean_neat.subs(neat_substitution).doit() - mean_next)
        )
        == sp.zeros(2, 1)
    )

    print("1. Mean of the propagated perturbation")
    print("---------------------------------------")
    print("E[Q_a] =")
    sp.pprint(E_Q_a)
    print("E[Q_θ] =")
    sp.pprint(E_Q_θ)
    print()
    print("With the abbreviations")
    print("α_k =")
    sp.pprint(α_def)
    print("S_k = P_k + m_k m_k^T =")
    sp.pprint(S_explicit)
    print()
    print("m_{k+1} =")
    sp.pprint(mean_neat)
    print()

    # ------------------------------------------------------------------
    # 2. Covariance to linear order
    # ------------------------------------------------------------------
    cov_linear = sp.expand(J * Pmat * J.T)

    print("2. Covariance to linear order")
    print("-----------------------------")
    print("pert(P_{k+1}) = J_k pert(P_k) J_k' + O(E[|pert(x_k)|^3])")
    print()
    print("P_{k+1,aa} =")
    sp.pprint(cov_linear[0, 0])
    print("P_{k+1,aθ} =")
    sp.pprint(cov_linear[0, 1])
    print("P_{k+1,θθ} =")
    sp.pprint(cov_linear[1, 1])
    print()

    # Future step once third and fourth moments are written in the notes:
    # keep Q_k in pert(x_{k+1}) and compute the covariance from
    # E[pert(x_{k+1}) pert(x_{k+1})'] - E[pert(x_{k+1})] E[pert(x_{k+1})]'.


if __name__ == "__main__":
    main()
