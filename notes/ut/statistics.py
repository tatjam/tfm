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
    Q_a = system["Q_a"]
    Q_θ = system["Q_θ"]

    m_a, m_θ = sp.symbols("m_a m_θ", real=True)
    P_aa, P_aθ, P_θθ = sp.symbols("P_aa P_aθ P_θθ", real=True)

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

    # Compact abbreviations for the mean update.
    α_k, B_k = sp.symbols("α_k B_k", real=True)
    μ_star, σ2_star = sp.symbols("μ_* σ_*²", real=True)
    ωp, ωpp = sp.symbols("ω'(g) ω''(g)")

    α_def = sp.diff(system["g"], θ)
    B_def = sp.factor(-E_Q_a)
    μ_star_def = m_a + α_def * m_θ
    σ2_star_def = P_aa + 2 * α_def * P_aθ + α_def**2 * P_θθ

    mean_neat = sp.Matrix(
        [
            m_a + α_k * m_θ - B_k,
            Δt * ωp * m_a
            + (1 + α_k * Δt * ωp) * m_θ
            + Δt * ωpp / 2 * (μ_star**2 + σ2_star)
            - Δt * ωp * B_k,
        ]
    )

    neat_substitution = {
        α_k: α_def,
        B_k: B_def,
        μ_star: μ_star_def,
        σ2_star: σ2_star_def,
    }
    assert (
        sp.simplify(
            sp.expand(mean_neat.subs(neat_substitution) - mean_next)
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
    print("B_k =")
    sp.pprint(B_def)
    print("μ_* =")
    sp.pprint(μ_star_def)
    print("σ_*² =")
    sp.pprint(σ2_star_def)
    print()
    print("m_{k+1,a} =")
    sp.pprint(mean_neat[0])
    print("m_{k+1,θ} =")
    sp.pprint(mean_neat[1])
    print()

    # ------------------------------------------------------------------
    # 2. Covariance to linear order
    # ------------------------------------------------------------------
    Pmat = sp.Matrix(
        [
            [P_aa, P_aθ],
            [P_aθ, P_θθ],
        ]
    )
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
