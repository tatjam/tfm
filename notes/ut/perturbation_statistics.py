#!/usr/bin/env python3
"""Symbolic derivation for "Estadísticas de la perturbación" in notes/ut.typ.

Map (notes/ut.typ, symplectic kick-drift map):
    g = a_{k+1} = a_k + dt K sin(theta_k)
    F^a(a, theta)     = a + dt K sin(theta)
    F^theta(a, theta) = theta + dt omega(a + dt K sin(theta))

Code shorthand used below
    da      = pert(a_k)
    dtheta  = pert(theta_k)
    m_a     = pert(mu_k)^(a)
    m_theta = pert(mu_k)^(theta)

The script is organised as:

    A. Taylor expansion of pert(x_{k+1}) around the nominal trajectory.
    B. Mean of pert(x_{k+1}): only mean and covariance of pert(x_k) enter.
    C. Centered special case pert(mu_k) = 0 (the quadratic mean correction).
    D. Covariance of pert(x_{k+1}) to linear order.
    E. Keeping the quadratic terms in the covariance: at this point, and only
       here, raw moments of orders 3 and 4 are needed.
    F. Optional Gaussian check for the fourth-order term.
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


def moment_symbol_from_exponents(da, dtheta, exps, moment_dict):
    """Map da^ea * dtheta^et to the corresponding raw-moment symbol."""
    raw_indices = []
    for v, e in zip((0, 1), exps):
        raw_indices.extend([v] * e)
    key = tuple(sorted(raw_indices))
    return moment_dict[key]


def build_moment_dicts():
    """Raw moments of orders 3 and 4, keyed by sorted coordinate indices."""
    names = {0: "a", 1: "t"}  # t stands for theta
    moment3 = {}
    for i in range(2):
        for j in range(2):
            for k in range(2):
                key = tuple(sorted((i, j, k)))
                if key not in moment3:
                    suffix = "".join(names[q] for q in key)
                    moment3[key] = sp.Symbol(f"M3_{suffix}")
    moment4 = {}
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for l in range(2):
                    key = tuple(sorted((i, j, k, l)))
                    if key not in moment4:
                        suffix = "".join(names[q] for q in key)
                        moment4[key] = sp.Symbol(f"M4_{suffix}")
    return moment3, moment4


def main():
    a, theta, dt, K = sp.symbols("a theta dt K", real=True)
    da, dtheta = sp.symbols("da dtheta", real=True)
    omega = sp.Function("omega")

    g = a + dt * K * sp.sin(theta)
    F_a = a + dt * K * sp.sin(theta)
    F_theta = theta + dt * omega(g)

    # ------------------------------------------------------------------
    # A. Taylor expansion of the perturbation map
    # ------------------------------------------------------------------
    grads = []
    hessians = []
    for F in (F_a, F_theta):
        grad = sp.Matrix([sp.diff(F, a), sp.diff(F, theta)]).applyfunc(
            clean_derivatives
        )
        H = sp.Matrix(
            [
                [sp.diff(F, a, a), sp.diff(F, a, theta)],
                [sp.diff(F, theta, a), sp.diff(F, theta, theta)],
            ]
        ).applyfunc(clean_derivatives)
        grads.append(grad)
        hessians.append(H)

    J = sp.Matrix([[grads[0][0], grads[0][1]], [grads[1][0], grads[1][1]]])
    H_a, H_theta = hessians
    dvec = sp.Matrix([da, dtheta])

    linear_a = clean_derivatives((grads[0].T * dvec)[0])
    linear_theta = clean_derivatives((grads[1].T * dvec)[0])

    quadratic_a = clean_derivatives(sp.Rational(1, 2) * (dvec.T * H_a * dvec)[0])
    quadratic_theta = clean_derivatives(
        sp.Rational(1, 2) * (dvec.T * H_theta * dvec)[0]
    )

    assert sp.simplify(J.det() - 1) == 0

    expected_quadratic_a = sp.expand(-dt * K / 2 * sp.sin(theta) * dtheta**2)
    expected_quadratic_theta = sp.expand(
        dt / 2 * sp.Symbol("omega''(g)") * (da + dt * K * sp.cos(theta) * dtheta) ** 2
        - dt**2 * K / 2 * sp.Symbol("omega'(g)") * sp.sin(theta) * dtheta**2
    )
    assert sp.simplify(quadratic_a - expected_quadratic_a) == 0
    assert sp.simplify(quadratic_theta - expected_quadratic_theta) == 0

    print("A. Taylor expansion around the nominal trajectory")
    print("---------------------------------------------------")
    print("g = a_{k+1} =", g)
    print()
    print("Jacobian J_k = dF/dx at the nominal point:")
    sp.pprint(J)
    print("det(J_k) =", sp.simplify(J.det()))
    print()
    print("pert(a_{k+1}) linear part:")
    print(" ", sp.expand(linear_a))
    print("pert(a_{k+1}) quadratic part:")
    print(" ", sp.expand(quadratic_a))
    print()
    print("pert(theta_{k+1}) linear part:")
    print(" ", sp.expand(linear_theta))
    print("pert(theta_{k+1}) quadratic part:")
    print(" ", sp.expand(quadratic_theta))
    print()
    print("Hessians used above:")
    print("H_a =")
    sp.pprint(H_a)
    print("H_theta =")
    sp.pprint(H_theta)
    print()
    print("Check: linear and quadratic terms match the expansion in notes/ut.typ.")
    print()

    # ------------------------------------------------------------------
    # B. Mean: only mean and covariance of pert(x_k) are needed
    # ------------------------------------------------------------------
    m_a, m_theta = sp.symbols("m_a m_theta", real=True)
    P_aa, P_a_theta, P_theta_theta = sp.symbols(
        "P_aa P_a_theta P_theta_theta", real=True
    )

    # Expectations of the quadratic monomials, directly from the definitions
    # of mean and covariance:
    #   E[da^2]        = Cov(a_k,a_k) + E[da]^2
    #   E[da*dtheta]   = Cov(a_k,theta_k) + E[da] E[dtheta]
    #   E[dtheta^2]    = Cov(theta_k,theta_k) + E[dtheta]^2
    second_moment_substitution = {
        da**2: P_aa + m_a**2,
        da * dtheta: P_a_theta + m_a * m_theta,
        dtheta * da: P_a_theta + m_a * m_theta,
        dtheta**2: P_theta_theta + m_theta**2,
    }

    E_quadratic_a = sp.expand(quadratic_a.subs(second_moment_substitution))
    E_quadratic_theta = sp.expand(quadratic_theta.subs(second_moment_substitution))

    mvec = sp.Matrix([m_a, m_theta])
    m_next_linear = J * mvec
    mean_next_a = sp.expand(m_next_linear[0] + E_quadratic_a)
    mean_next_theta = sp.expand(m_next_linear[1] + E_quadratic_theta)

    print("B. Mean of the propagated perturbation")
    print("---------------------------------------")
    print("The expectations needed from the quadratic terms are")
    print("  E[da^2]          =", second_moment_substitution[da**2])
    print("  E[da*dtheta]     =", second_moment_substitution[da * dtheta])
    print("  E[dtheta^2]      =", second_moment_substitution[dtheta**2])
    print()
    print("  E[quadratic_a]     =", E_quadratic_a)
    print("  E[quadratic_theta] =", E_quadratic_theta)
    print()
    print("Hence, up to O(E[|pert(x_k)|^3]):")
    print("  m_{k+1,a}     =", mean_next_a)
    print("  m_{k+1,theta} =", mean_next_theta)
    print()

    # ------------------------------------------------------------------
    # C. Centered special case pert(mu_k) = 0
    # ------------------------------------------------------------------
    c_a = sp.expand(E_quadratic_a.subs({m_a: 0, m_theta: 0}))
    c_theta = sp.expand(E_quadratic_theta.subs({m_a: 0, m_theta: 0}))

    print("C. Centered special case pert(mu_k) = 0")
    print("--------------------------------------")
    print("  c_a     =", c_a)
    print("  c_theta =", c_theta)
    print()

    # ------------------------------------------------------------------
    # D. Covariance to linear order
    # ------------------------------------------------------------------
    Pmat = sp.Matrix([[P_aa, P_a_theta], [P_a_theta, P_theta_theta]])
    cov_linear = sp.simplify(J * Pmat * J.T)

    print("D. Covariance to linear order")
    print("-----------------------------")
    print("By definition:")
    print(
        "  pert(P_{k+1}) = E[(pert(x_{k+1}) - pert(mu_{k+1}))"
        " (pert(x_{k+1}) - pert(mu_{k+1}))']"
    )
    print("Using only the linear part of the map gives:")
    print("  pert(P_{k+1}) = J_k pert(P_k) J_k' + O(E[|pert(x_k)|^3])")
    print()
    print("J_k P_k J_k' =")
    sp.pprint(cov_linear)
    print()

    # ------------------------------------------------------------------
    # E. Keeping the quadratic terms in the covariance
    # ------------------------------------------------------------------
    # Now—and only now—third and fourth raw moments are needed.
    moment3, moment4 = build_moment_dicts()

    print("E. Keeping the quadratic terms in the covariance")
    print("-------------------------------------------------")
    print("At this point the following raw moments appear:")
    for key, sym in sorted(moment3.items()):
        labels = " ".join(("da" if q == 0 else "dtheta") for q in key)
        print(f"  {sym} = E[{labels}]")
    for key, sym in sorted(moment4.items()):
        labels = " ".join(("da" if q == 0 else "dtheta") for q in key)
        print(f"  {sym} = E[{labels}]")
    print()

    # We keep the full quadratic Taylor map:
    #   pert(x_{k+1}) = J pert(x_k) + Q(pert(x_k)) + O(|pert(x_k)|^3)
    # with Q = (quadratic_a, quadratic_theta).
    Q = [sp.expand(quadratic_a), sp.expand(quadratic_theta)]
    vars2 = (da, dtheta)

    def monomial_coeffs(poly):
        return {exp: coeff for exp, coeff in sp.Poly(poly, *vars2).terms()}

    # E[pert_j * Q_p], j = a or theta, p = a or theta.
    E_pert_Q = sp.zeros(2, 2)
    for p, Qp in enumerate(Q):
        coeffs = monomial_coeffs(Qp)
        for j in range(2):
            total = 0
            for (ea, et), coeff in coeffs.items():
                exps = [ea, et]
                exps[j] += 1
                assert sum(exps) == 3
                total += coeff * moment_symbol_from_exponents(
                    da, dtheta, tuple(exps), moment3
                )
            E_pert_Q[j, p] = sp.expand(total)

    # E[Q_i * Q_p], i,p = a or theta.
    E_QQ = sp.zeros(2, 2)
    for i, Qi in enumerate(Q):
        ci = monomial_coeffs(Qi)
        for p, Qp in enumerate(Q):
            cp = monomial_coeffs(Qp)
            total = 0
            for (eia, eit), c_i in ci.items():
                for (epa, ept), c_p in cp.items():
                    exps = (eia + epa, eit + ept)
                    assert sum(exps) == 4
                    total += (
                        c_i
                        * c_p
                        * moment_symbol_from_exponents(da, dtheta, exps, moment4)
                    )
            E_QQ[i, p] = sp.expand(total)

    print("The two expectations that are not determined by mean/covariance alone are:")
    print()
    print("  E[pert_i(x_k) Q_p(pert(x_k))]")
    sp.pprint(E_pert_Q)
    print()
    print("  E[Q_i(pert(x_k)) Q_p(pert(x_k))]")
    sp.pprint(E_QQ)
    print()

    # Raw second moments of pert(x_k), written directly as P + m m'.
    raw_second = Pmat + mvec * mvec.T
    mean_next = sp.Matrix([mean_next_a, mean_next_theta])
    raw_second_next = sp.simplify(
        J * raw_second * J.T + J * E_pert_Q + (J * E_pert_Q).T + E_QQ
    )
    cov_quadratic = sp.simplify(raw_second_next - mean_next * mean_next.T)
    assert sp.simplify(cov_quadratic - cov_quadratic.T) == sp.zeros(2, 2)

    print("Therefore:")
    print("  E[pert(x_{k+1}) pert(x_{k+1})']")
    print("    = J_k (P_k + m_k m_k') J_k'")
    print("      + J_k E[pert(x_k) Q_k(pert(x_k))']")
    print("      + E[Q_k(pert(x_k)) pert(x_k)'] J_k'")
    print("      + E[Q_k(pert(x_k)) Q_k(pert(x_k))']")
    print("      + O(E[|pert(x_k)|^4]),")
    print("and")
    print("  pert(P_{k+1}) = E[pert(x_{k+1}) pert(x_{k+1})']")
    print("                  - pert(mu_{k+1}) pert(mu_{k+1})'.")
    print()
    print("Conclusion: after keeping the quadratic terms, the covariance is not")
    print("closed in terms of pert(mu_k) and pert(P_k) alone; moments of orders")
    print("3 and 4 enter. A closure assumption (e.g. Gaussianity) is needed to")
    print("express them in terms of the mean and covariance.")
    print()

    # ------------------------------------------------------------------
    # F. Optional Gaussian check
    # ------------------------------------------------------------------
    # If xi = pert(x_k) is zero-mean Gaussian with covariance P, then
    #   E[pert_j Q_p] = 0
    # and, with Q_i = 1/2 xi' H_i xi,
    #   Cov(Q_i, Q_p) = 1/2 tr(H_i P H_p P).
    cov_Q_gaussian = sp.zeros(2, 2)
    for i, Hi in enumerate((H_a, H_theta)):
        for p, Hp in enumerate((H_a, H_theta)):
            cov_Q_gaussian[i, p] = sp.simplify(
                sp.Rational(1, 2) * sp.trace(Hi * Pmat * Hp * Pmat)
            )

    print("F. Optional zero-mean Gaussian check")
    print("------------------------------------")
    print("For a zero-mean Gaussian perturbation:")
    print("  E[pert_j Q_p] = 0")
    print("  Cov(Q_i, Q_p) = 1/2 tr(H_i P H_p P)")
    sp.pprint(cov_Q_gaussian)
    print()

    # Also retain the exact input perturbation substitutions for debugging.
    print("Check: J_k det =", sp.simplify(J.det()))


if __name__ == "__main__":
    main()
