#!/usr/bin/env python3
"""Symbolic Taylor expansion of the kick-drift map in notes/ut.typ.

Map:
    a_{k+1} = F^a(a_k, theta_k) = a_k + dt K sin(theta_k)
    theta_{k+1} = F^theta(a_k, theta_k)
                = theta_k + dt omega(a_k + dt K sin(theta_k))

The script expands both scalar components of F to second order around a
nominal point (a, theta) in the perturbation xi = (xi_a, xi_theta), and
prints the gradients, the two 2x2 Hessian matrices, and the quadratic
forms.  omega is kept as an unspecified smooth function; its derivatives
are printed as omega'(g) and omega''(g), where g = a_{k+1}.
"""

import sympy as sp


def clean_derivatives(expr):
    """Replace SymPy's Subs(Derivative(omega(...))) by omega'(g), omega''(g)."""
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


def main():
    a, theta, dt, K = sp.symbols("a theta dt K", real=True)
    xi_a, xi_theta = sp.symbols("xi_a xi_theta", real=True)
    omega = sp.Function("omega")

    g = a + dt * K * sp.sin(theta)

    F_a = a + dt * K * sp.sin(theta)
    F_theta = theta + dt * omega(g)

    xi = sp.Matrix([xi_a, xi_theta])

    print("g = a_{k+1} =", g)
    print("F^a     =", F_a)
    print("F^theta =", F_theta)
    print()

    for name, F in [("F^a", F_a), ("F^theta", F_theta)]:
        grad = sp.Matrix([sp.diff(F, a), sp.diff(F, theta)])
        H = sp.Matrix(
            [
                [sp.diff(F, a, a), sp.diff(F, a, theta)],
                [sp.diff(F, theta, a), sp.diff(F, theta, theta)],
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
        print("linear term:", sp.expand(linear))
        print("quadratic term:", sp.expand(quadratic))
        print()

    # Mean correction vector c = (c_a, c_theta) obtained by replacing
    # xi_i xi_j with the covariance entries P_ij.
    P_aa, P_a_theta, P_theta_theta = sp.symbols("P_aa P_a_theta P_theta_theta")
    substitution = {
        xi_a**2: P_aa,
        xi_a * xi_theta: P_a_theta,
        xi_theta * xi_a: P_a_theta,
        xi_theta**2: P_theta_theta,
    }

    c_components = []
    for F in (F_a, F_theta):
        H = sp.Matrix(
            [
                [sp.diff(F, a, a), sp.diff(F, a, theta)],
                [sp.diff(F, theta, a), sp.diff(F, theta, theta)],
            ]
        )
        quadratic = sp.expand((sp.Rational(1, 2) * (xi.T * H * xi)[0]))
        quadratic = sp.expand(quadratic.subs(substitution))
        c_components.append(sp.expand(clean_derivatives(quadratic)))

    print("=== Mean correction c = (c_a, c_theta) ===")
    print("c_a     =", c_components[0])
    print("c_theta =", c_components[1])
    print()


if __name__ == "__main__":
    main()
