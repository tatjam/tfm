#!/usr/bin/env python3
"""Symbolic Taylor expansion of the kick-drift map in notes/ut.typ.

Map:
    a_{k+1} = F^a(a_k, θ_k) = a_k + Δt u(θ_k)
    θ_{k+1} = F^θ(a_k, θ_k)
                = θ_k + Δt ω(a_k + Δt u(θ_k))

Here u(θ) = -V'(θ) is the perturbation potential's kick function.  The
script expands both scalar components of F to second order around a
nominal point (a, θ) in the perturbation δ = (δa, δθ) =
(pert(a_k), pert(θ_k)), and prints the gradients, the two 2x2 Hessian
matrices, and the quadratic forms.  ω and u are kept as unspecified
smooth functions; their derivatives are printed as ω'(g), ω''(g),
u'(θ), u''(θ), where g = a_{k+1}.

It also uses those quadratic terms to expand the mean and covariance of
pert(x_{k+1}).  The covariance expansion keeps the cubic and quartic raw
moments that multiply the quadratic term, so it is exact for the quadratic
Taylor map (it is not closed in terms of mean and covariance alone).

`build_system()` is imported by `statistics.py` so the Taylor expansion is
not duplicated there.
"""

import sympy as sp


def clean_derivatives(expr):
    """Replace SymPy derivative objects by readable derivative symbols."""
    replacements = {}
    for sub in expr.atoms(sp.Subs):
        der = sub.expr
        count = getattr(der, "derivative_count", 0)
        fname = der.expr.func.__name__
        if fname == "ω":
            if count == 1:
                repl = sp.Symbol("ω'(g)")
            elif count == 2:
                repl = sp.Symbol("ω''(g)")
            else:
                repl = sp.Symbol(f"ω^({count})(g)")
        elif fname == "u":
            if count == 1:
                repl = sp.Symbol("u'(θ)")
            elif count == 2:
                repl = sp.Symbol("u''(θ)")
            else:
                repl = sp.Symbol(f"u^({count})(θ)")
        else:
            continue
        replacements[sub] = repl
    expr = expr.xreplace(replacements)

    replacements = {}
    for der in expr.atoms(sp.Derivative):
        count = getattr(der, "derivative_count", 0)
        fname = der.expr.func.__name__
        if fname == "u":
            if count == 1:
                repl = sp.Symbol("u'(θ)")
            elif count == 2:
                repl = sp.Symbol("u''(θ)")
            else:
                repl = sp.Symbol(f"u^({count})(θ)")
        elif fname == "ω":
            if count == 1:
                repl = sp.Symbol("ω'(g)")
            elif count == 2:
                repl = sp.Symbol("ω''(g)")
            else:
                repl = sp.Symbol(f"ω^({count})(g)")
        else:
            continue
        replacements[der] = repl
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


def raw_moment_symbols():
    """Return raw moment symbols E[δa^i δθ^j] for orders 2, 3 and 4.

    Order 2 uses S_ij, order 3 uses T_ijk, order 4 uses R_ijkl.
    """
    moments = {}
    prefixes = {2: "S", 3: "T", 4: "R"}
    for order in (2, 3, 4):
        for i in range(order + 1):
            j = order - i
            suffix = "a" * i + "θ" * j
            name = f"{prefixes[order]}_{suffix}"
            moments[(i, j)] = sp.Symbol(name, real=True)
    return moments


def expect_polynomial(expr, delta, moments):
    """Replace each monomial δa^i δθ^j by its raw-moment symbol."""
    poly = sp.Poly(sp.expand(expr), *delta)
    result = sp.Integer(0)
    for exponent, coeff in poly.terms():
        if exponent not in moments:
            raise ValueError(f"No moment symbol for exponent {exponent}")
        result += coeff * moments[exponent]
    return sp.expand(result)


def mean_expansion(system):
    """Expand the mean correction E[Q_k] using the quadratic terms."""
    delta = sp.Matrix([system["δa"], system["δθ"]])
    Q = sp.Matrix([system["Q_a"], system["Q_θ"]])
    moments = raw_moment_symbols()
    E_Q = Q.applyfunc(lambda expr: expect_polynomial(expr, delta, moments))
    return {
        "moments": moments,
        "Q": Q,
        "E_Q": E_Q,
    }


def covariance_expansion(system):
    """Expand Cov(pert(x_{k+1})) using J_k and the quadratic terms Q_k.

    With pert(x_{k+1}) = J_k δ + Q_k(δ) + O(|δ|^3),

        P_{k+1} = J_k P_k J_k' + J_k Cov(δ, Q_k)
                  + Cov(δ, Q_k)' J_k' + Cov(Q_k, Q_k).

    Equivalently, in terms of the raw second moment
    S_k = P_k + m_k m_k' and E[Q_k] from `mean_expansion`,

        m_{k+1} = J_k m_k + E[Q_k],
        S_{k+1} = J_k S_k J_k' + J_k E[δ Q_k']
                  + E[Q_k δ'] J_k' + E[Q_k Q_k'],
        P_{k+1} = S_{k+1} - m_{k+1} m_{k+1}'.
    """
    delta = sp.Matrix([system["δa"], system["δθ"]])
    J = system["J"]

    mean = mean_expansion(system)
    moments = mean["moments"]
    Q = mean["Q"]
    E_Q = mean["E_Q"]

    m_a, m_θ = sp.symbols("m_a m_θ", real=True)
    P_aa, P_aθ, P_θθ = sp.symbols("P_aa P_aθ P_θθ", real=True)
    m = sp.Matrix([m_a, m_θ])
    P = sp.Matrix([[P_aa, P_aθ], [P_aθ, P_θθ]])
    S = sp.Matrix(
        [
            [moments[(2, 0)], moments[(1, 1)]],
            [moments[(1, 1)], moments[(0, 2)]],
        ]
    )

    E_delta_Q = sp.Matrix(
        2,
        2,
        lambda j, p: expect_polynomial(
            delta[j] * Q[p], delta, moments
        ),
    )
    E_QQ = sp.Matrix(
        2,
        2,
        lambda i, p: expect_polynomial(
            Q[i] * Q[p], delta, moments
        ),
    )

    m_next = (J * m + E_Q).applyfunc(sp.expand)
    S_next = (
        J * S * J.T
        + J * E_delta_Q
        + E_delta_Q.T * J.T
        + E_QQ
    ).applyfunc(sp.expand)
    P_next = (S_next - m_next * m_next.T).applyfunc(sp.expand)

    Cov_delta_Q = (E_delta_Q - m * E_Q.T).applyfunc(sp.expand)
    Cov_QQ = (E_QQ - E_Q * E_Q.T).applyfunc(sp.expand)
    P_next_decomposed = (
        J * P * J.T
        + J * Cov_delta_Q
        + Cov_delta_Q.T * J.T
        + Cov_QQ
    ).applyfunc(sp.expand)

    # P = S - m m', so both forms must agree.
    s_to_p = {
        moments[(2, 0)]: P_aa + m_a**2,
        moments[(1, 1)]: P_aθ + m_a * m_θ,
        moments[(0, 2)]: P_θθ + m_θ**2,
    }
    assert (
        sp.simplify(
            P_next.subs(s_to_p)
            - P_next_decomposed.subs(s_to_p)
        )
        == sp.zeros(2, 2)
    )
    assert sp.simplify(P_next - P_next.T) == sp.zeros(2, 2)

    return {
        "moments": moments,
        "Q": Q,
        "E_Q": E_Q,
        "E_delta_Q": E_delta_Q,
        "E_QQ": E_QQ,
        "S": S,
        "P": P,
        "m": m,
        "m_next": m_next,
        "S_next": S_next,
        "P_next": P_next,
        "Cov_delta_Q": Cov_delta_Q,
        "Cov_QQ": Cov_QQ,
        "P_next_decomposed": P_next_decomposed,
    }


def build_system():
    """Build the map, Jacobian and quadratic terms around the nominal point."""
    a, θ, Δt = sp.symbols("a θ Δt", real=True)
    δa, δθ = sp.symbols("δa δθ", real=True)
    ω = sp.Function("ω")
    u = sp.Function("u")

    variables = (a, θ)
    delta = sp.Matrix([δa, δθ])

    g = a + Δt * u(θ)
    F_a = a + Δt * u(θ)
    F_θ = θ + Δt * ω(g)

    grad_a, H_a, linear_a, Q_a = taylor_terms(F_a, variables, delta)
    grad_θ, H_θ, linear_θ, Q_θ = taylor_terms(F_θ, variables, delta)

    J = sp.Matrix.vstack(grad_a.T, grad_θ.T)

    return {
        "a": a,
        "θ": θ,
        "Δt": Δt,
        "δa": δa,
        "δθ": δθ,
        "ω": ω,
        "u": u,
        "g": g,
        "F_a": F_a,
        "F_θ": F_θ,
        "J": J,
        "H_a": H_a,
        "H_θ": H_θ,
        "grad_a": grad_a,
        "grad_θ": grad_θ,
        "linear_a": linear_a,
        "linear_θ": linear_θ,
        "Q_a": Q_a,
        "Q_θ": Q_θ,
    }


def main():
    system = build_system()

    print("g = a_{k+1} =")
    sp.pprint(system["g"])
    print("F^a =")
    sp.pprint(system["F_a"])
    print("F^θ =")
    sp.pprint(system["F_θ"])
    print()

    print("J_k =")
    sp.pprint(system["J"])
    print("det(J_k) =")
    sp.pprint(sp.simplify(system["J"].det()))
    print()

    for name, H, linear, quadratic in [
        ("F^a", system["H_a"], system["linear_a"], system["Q_a"]),
        ("F^θ", system["H_θ"], system["linear_θ"], system["Q_θ"]),
    ]:
        print(f"=== {name} ===")
        print("Hessian:")
        sp.pprint(H)
        print("linear term:")
        sp.pprint(linear)
        print("quadratic term:")
        sp.pprint(quadratic)
        print()

    cov = covariance_expansion(system)
    print("=== Covariance expansion (quadratic terms kept) ===")
    print("E[Q_k] (mean correction, reused from the mean expansion):")
    sp.pprint(cov["E_Q"])
    print("E[δ Q_k^T]:")
    sp.pprint(cov["E_delta_Q"])
    print("E[Q_k Q_k^T]:")
    sp.pprint(cov["E_QQ"])
    print()
    print("m_{k+1} = J_k m_k + E[Q_k]:")
    sp.pprint(cov["m_next"])
    print("S_{k+1} = J_k S_k J_k' + J_k E[δ Q_k']")
    print("          + E[Q_k δ'] J_k' + E[Q_k Q_k']:")
    sp.pprint(cov["S_next"])
    print("P_{k+1} = S_{k+1} - m_{k+1} m_{k+1}'")
    print("        = J_k P_k J_k' + J_k Cov(δ, Q_k)")
    print("          + Cov(δ, Q_k)' J_k' + Cov(Q_k, Q_k)")
    print("Cov(δ, Q_k) = E[δ Q_k'] - m_k E[Q_k]':")
    sp.pprint(cov["Cov_delta_Q"])
    print("Cov(Q_k, Q_k) = E[Q_k Q_k'] - E[Q_k] E[Q_k]':")
    sp.pprint(cov["Cov_QQ"])
    print()


if __name__ == "__main__":
    main()
