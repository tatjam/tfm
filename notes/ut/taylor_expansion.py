#!/usr/bin/env python3
"""Symbolic Taylor expansion of the kick-drift map in notes/ut.typ.

Map:
    a_{k+1} = F^a(a_k, θ_k) = a_k + Δt K sin(θ_k)
    θ_{k+1} = F^θ(a_k, θ_k)
                = θ_k + Δt ω(a_k + Δt K sin(θ_k))

The script expands both scalar components of F to second order around a
nominal point (a, θ) in the perturbation δ = (δa, δθ) =
(pert(a_k), pert(θ_k)), and prints the gradients, the two 2x2 Hessian
matrices, and the quadratic forms.  ω is kept as an unspecified smooth
function; its derivatives are printed as ω'(g) and ω''(g), where
g = a_{k+1}.

`build_system()` is imported by `statistics.py` so the Taylor expansion is
not duplicated there.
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


def build_system():
    """Build the map, Jacobian and quadratic terms around the nominal point."""
    a, θ, Δt, K = sp.symbols("a θ Δt K", real=True)
    δa, δθ = sp.symbols("δa δθ", real=True)
    ω = sp.Function("ω")

    variables = (a, θ)
    delta = sp.Matrix([δa, δθ])

    g = a + Δt * K * sp.sin(θ)
    F_a = a + Δt * K * sp.sin(θ)
    F_θ = θ + Δt * ω(g)

    grad_a, H_a, linear_a, Q_a = taylor_terms(F_a, variables, delta)
    grad_θ, H_θ, linear_θ, Q_θ = taylor_terms(F_θ, variables, delta)

    J = sp.Matrix.vstack(grad_a.T, grad_θ.T)

    return {
        "a": a,
        "θ": θ,
        "Δt": Δt,
        "K": K,
        "δa": δa,
        "δθ": δθ,
        "ω": ω,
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


if __name__ == "__main__":
    main()
