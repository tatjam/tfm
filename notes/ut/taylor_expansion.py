#!/usr/bin/env python3
"""Symbolic Taylor expansion of the kick-drift map in notes/ut.typ.

Map:
    a_{k+1} = F^a(a_k, θ_k) = a_k + dt K sin(θ_k)
    θ_{k+1} = F^θ(a_k, θ_k)
                = θ_k + dt ω(a_k + dt K sin(θ_k))

The script expands both scalar components of F to second order around a
nominal point (a, θ) in the perturbation xi = (xi_a, xi_θ), and
prints the gradients, the two 2x2 Hessian matrices, and the quadratic
forms.  ω is kept as an unspecified smooth function; its derivatives
are printed as ω'(g) and ω''(g), where g = a_{k+1}.
"""

import sympy as sp


def clean_derivatives(expr):
    """Replace SymPy's Subs(Derivative(ω(...))) by ω'(g), ω''(g)."""
    replacements = {}
    for sub in expr.atoms(sp.Subs):
        count = getattr(sub.expr, "derivative_count", 0)
        if count == 1:
            repl = sp.Symbol("ω'(g)")
        elif count == 2:
            repl = sp.Symbol("ω''(g)")
        else:
            repl = sp.Symbol(f"ω^({count})(g)")
        replacements[sub] = repl
    return sp.simplify(expr.xreplace(replacements))


def main():
    a, θ, dt, K = sp.symbols("a θ dt K", real=True)
    xi_a, xi_θ = sp.symbols("xi_a xi_θ", real=True)
    ω = sp.Function("ω")

    g = a + dt * K * sp.sin(θ)

    F_a = a + dt * K * sp.sin(θ)
    F_θ = θ + dt * ω(g)

    xi = sp.Matrix([xi_a, xi_θ])

    print("g = a_{k+1} =", g)
    print("F^a     =", F_a)
    print("F^θ =", F_θ)
    print()

    for name, F in [("F^a", F_a), ("F^θ", F_θ)]:
        grad = sp.Matrix([sp.diff(F, a), sp.diff(F, θ)])
        H = sp.Matrix(
            [
                [sp.diff(F, a, a), sp.diff(F, a, θ)],
                [sp.diff(F, θ, a), sp.diff(F, θ, θ)],
            ]
        )
        grad = grad.applyfunc(clean_derivatives)
        H = H.applyfunc(clean_derivatives)

        linear = clean_derivatives((grad.T * xi)[0])
        quadratic = clean_derivatives((sp.Rational(1, 2) * (xi.T * H * xi)[0]))

        print(f"=== {name} ===")
        print("gradient:")
        sp.pprint(grad)
        print("Hessian:")
        sp.pprint(H)
        print("linear term:")
        sp.pprint(sp.expand(linear))
        print("quadratic term:")
        sp.pprint(sp.expand(quadratic))
        print()

    # Mean correction vector c = (c_a, c_θ) obtained by replacing
    # xi_i xi_j with the covariance entries P_ij.
    P_aa, P_a_θ, P_θ_θ = sp.symbols("P_aa P_a_θ P_θ_θ")
    substitution = {
        xi_a**2: P_aa,
        xi_a * xi_θ: P_a_θ,
        xi_θ * xi_a: P_a_θ,
        xi_θ**2: P_θ_θ,
    }

    c_components = []
    for F in (F_a, F_θ):
        H = sp.Matrix(
            [
                [sp.diff(F, a, a), sp.diff(F, a, θ)],
                [sp.diff(F, θ, a), sp.diff(F, θ, θ)],
            ]
        )
        quadratic = sp.expand((sp.Rational(1, 2) * (xi.T * H * xi)[0]))
        quadratic = sp.expand(quadratic.subs(substitution))
        c_components.append(sp.expand(clean_derivatives(quadratic)))

    print("=== Mean correction c = (c_a, c_θ) ===")
    print("c_a     =", c_components[0])
    print("c_θ =", c_components[1])
    print()


if __name__ == "__main__":
    main()
