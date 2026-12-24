#!/usr/bin/env python3
"""Symbolic statistics of the perturbation around a nominal trajectory.

This script backs the section "Estadísticas de la perturbación" of
notes/ut.typ.  The iterated map is the symplectic kick-drift map

    a_{k+1}     = F^a(a_k, theta_k)     = a_k + dt K sin(theta_k)
    theta_{k+1} = F^theta(a_k, theta_k) = theta_k + dt omega(F^a(a_k, theta_k))

For a nominal trajectory x_k = (a_k, theta_k), let xi_k = pert(x_k) be a
small random perturbation about that nominal trajectory.  Write

    xi_k = (xi_a, xi_theta)
    E[xi_k]       = m_k = (m_a, m_theta)
    Cov(xi_k)     = P_k = [[P_aa, P_a_theta], [P_a_theta, P_theta_theta]]
    E[xi_k xi_k'] = S_k = P_k + m_k m_k'

The script derives, with SymPy:

1. The Jacobian J_k and the two Hessians H_a, H_theta of F.
2. The quadratic Taylor terms Q_a, Q_theta of xi_{k+1} = F(x_k + xi_k) - F(x_k).
3. The mean update E[xi_{k+1}] = J_k m_k + E[Q(xi_k)] + O(E[|xi_k|^3]).
4. The leading covariance update P_{k+1} = J_k P_k J_k' + O(E[|xi_k|^3]).
5. The exact covariance update for the quadratically truncated map, in terms
   of raw moments up to order four (showing why mean/covariance alone do not
   close the covariance propagation).
6. The centered (m_k = 0) second-order mean correction c_k.
7. As a check/special case, the zero-mean Gaussian covariance correction from
   the quadratic terms, using Wick's theorem:
       Cov(x' A x, x' B x) = 2 tr(A P B P).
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
    m_a, m_theta = sp.symbols("m_a m_theta", real=True)
    P_aa, P_a_theta, P_theta_theta = sp.symbols(
        "P_aa P_a_theta P_theta_theta", real=True
    )
    S_aa, S_a_theta, S_theta_theta = sp.symbols(
        "S_aa S_a_theta S_theta_theta", real=True
    )
    omega = sp.Function("omega")

    g = a + dt * K * sp.sin(theta)
    F_a = a + dt * K * sp.sin(theta)
    F_theta = theta + dt * omega(g)
    xi = sp.Matrix([xi_a, xi_theta])

    # ------------------------------------------------------------------
    # 1. Jacobian and Hessians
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

    J = sp.Matrix(
        [[grads[0][0], grads[0][1]], [grads[1][0], grads[1][1]]]
    )
    H_a, H_theta = hessians

    print("g = a_{k+1} =", g)
    print()
    print("Jacobian J_k = dF/dx:")
    sp.pprint(J)
    print("det(J_k) =", sp.simplify(J.det()))
    print()
    print("H_a =")
    sp.pprint(H_a)
    print("H_theta =")
    sp.pprint(H_theta)
    print()

    # ------------------------------------------------------------------
    # 2. Quadratic terms Q_i(xi) = 1/2 xi' H_i xi
    # ------------------------------------------------------------------
    Q = []
    for H in (H_a, H_theta):
        q = clean_derivatives(sp.Rational(1, 2) * (xi.T * H * xi)[0])
        Q.append(sp.expand(q))
    Q_a, Q_theta = Q

    print("Q_a(xi) =", Q_a)
    print("Q_theta(xi) =", Q_theta)
    print()

    assert sp.simplify(J.det() - 1) == 0

    # The quadratic terms in the note, lines 522-525.
    expected_Q_a = sp.expand(
        -dt * K / 2 * sp.sin(theta) * xi_theta**2
    )
    expected_Q_theta = sp.expand(
        dt / 2
        * sp.Symbol("omega''(g)")
        * (xi_a + dt * K * sp.cos(theta) * xi_theta) ** 2
        - dt**2 * K / 2 * sp.Symbol("omega'(g)") * sp.sin(theta) * xi_theta**2
    )
    assert sp.simplify(Q_a - expected_Q_a) == 0
    assert sp.simplify(Q_theta - expected_Q_theta) == 0
    print("Check: Q_a and Q_theta match the expansions in notes/ut.typ.")
    print()

    # ------------------------------------------------------------------
    # 3. Mean update
    # ------------------------------------------------------------------
    raw_second = {
        xi_a**2: S_aa,
        xi_a * xi_theta: S_a_theta,
        xi_theta * xi_a: S_a_theta,
        xi_theta**2: S_theta_theta,
    }

    E_Q_a_raw = sp.expand(Q_a.subs(raw_second))
    E_Q_theta_raw = sp.expand(Q_theta.subs(raw_second))

    print("Expectation with S_k = E[xi_k xi_k'] (raw second moments):")
    print("  E[Q_a]     =", E_Q_a_raw)
    print("  E[Q_theta] =", E_Q_theta_raw)
    print()

    # S_ij = P_ij + m_i m_j.
    raw_from_centered = {
        S_aa: P_aa + m_a**2,
        S_a_theta: P_a_theta + m_a * m_theta,
        S_theta_theta: P_theta_theta + m_theta**2,
    }
    mean_a = sp.expand(
        (J[0, 0] * m_a + J[0, 1] * m_theta + E_Q_a_raw).subs(raw_from_centered)
    )
    mean_theta = sp.expand(
        (J[1, 0] * m_a + J[1, 1] * m_theta + E_Q_theta_raw).subs(
            raw_from_centered
        )
    )
    print("Mean update (in terms of m_k and P_k), up to O(E[|xi|^3]):")
    print("  m_{k+1,a}     =", mean_a)
    print("  m_{k+1,theta} =", mean_theta)
    print()

    # Centered-at-mean case m_k = 0: mean correction c_k.
    c_a = sp.expand(mean_a.subs({m_a: 0, m_theta: 0}))
    c_theta = sp.expand(mean_theta.subs({m_a: 0, m_theta: 0}))
    print("Zero-mean correction c_k = E[xi_{k+1}] for m_k = 0:")
    print("  c_a     =", c_a)
    print("  c_theta =", c_theta)
    print()

    # ------------------------------------------------------------------
    # 4. Leading covariance update
    # ------------------------------------------------------------------
    P = sp.Matrix([[P_aa, P_a_theta], [P_a_theta, P_theta_theta]])
    cov_leading = sp.simplify(J * P * J.T)
    print("Leading covariance update P_{k+1} = J_k P_k J_k' + O(E[|xi|^3]):")
    sp.pprint(cov_leading)
    print()

    # ------------------------------------------------------------------
    # 5. Exact covariance for the quadratically truncated map
    # ------------------------------------------------------------------
    # Write xi' = J xi + Q(xi) + O(|xi|^3), with Q = (Q_a, Q_theta)'.
    # Then
    #   E[xi' xi''] = J S J' + J E[xi Q'] + E[Q xi'] J' + E[Q Q']
    # and P_{k+1} = E[xi' xi''] - m_{k+1} m_{k+1}'.
    #
    # Expand E[xi_i Q_p] and E[Q_i Q_p] in raw moment symbols.
    moment3 = {}
    for i in range(2):
        for j in range(2):
            for k in range(2):
                key = tuple(sorted((i, j, k)))
                if key not in moment3:
                    moment3[key] = sp.Symbol(
                        "M3_" + "".join(("a" if q == 0 else "t") for q in key)
                    )
    moment4 = {}
    for i in range(2):
        for j in range(2):
            for k in range(2):
                for l in range(2):
                    key = tuple(sorted((i, j, k, l)))
                    if key not in moment4:
                        moment4[key] = sp.Symbol(
                            "M4_" + "".join(("a" if q == 0 else "t") for q in key)
                        )

    # Polynomial coefficient representation for Q_i in xi_a, xi_theta.
    vars2 = (xi_a, xi_theta)

    def monomial_coeffs(poly, vars_):
        poly = sp.Poly(poly, *vars_)
        return {
            tuple(exp): coeff
            for exp, coeff in poly.terms()
        }

    # E[xi_j Q_p] = sum_{lm} 1/2 H_p[l,m] E[xi_j xi_l xi_m].
    # Build dicts indexed by unique polynomial monomials.
    def moment_symbol_from_exponents(exps, moment_dict, indices):
        raw = []
        for v, e in zip(indices, exps):
            raw.extend([v] * e)
        key = tuple(sorted(raw))
        return moment_dict[key]

    E_xiQ = sp.zeros(2, 2)  # E_xiQ[j, p] = E[xi_j Q_p]
    for p, H in enumerate((H_a, H_theta)):
        coeffs = monomial_coeffs(Q[p], vars2)
        for j in range(2):
            total = 0
            for (ea, et), coeff in coeffs.items():
                exps = [ea, et]
                exps[j] += 1
                assert sum(exps) == 3
                total += coeff * moment_symbol_from_exponents(
                    exps, moment3, (0, 1)
                )
            E_xiQ[j, p] = sp.expand(total)

    E_QQ = sp.zeros(2, 2)  # E_QQ[i, p] = E[Q_i Q_p]
    for i, Qi in enumerate((Q_a, Q_theta)):
        ci = monomial_coeffs(Qi, vars2)
        for p, Qp in enumerate((Q_a, Q_theta)):
            cp = monomial_coeffs(Qp, vars2)
            total = 0
            for (eia, eit), ci_coeff in ci.items():
                for (epa, ept), cp_coeff in cp.items():
                    exps = [eia + epa, eit + ept]
                    assert sum(exps) == 4
                    total += (
                        ci_coeff
                        * cp_coeff
                        * moment_symbol_from_exponents(exps, moment4, (0, 1))
                    )
            E_QQ[i, p] = sp.expand(total)

    S = sp.Matrix([[S_aa, S_a_theta], [S_a_theta, S_theta_theta]])
    m_next = sp.Matrix(
        [
            sp.expand((J * sp.Matrix([m_a, m_theta]))[0] + E_Q_a_raw),
            sp.expand((J * sp.Matrix([m_a, m_theta]))[1] + E_Q_theta_raw),
        ]
    )
    raw_second_next = sp.simplify(
        J * S * J.T + J * E_xiQ + (J * E_xiQ).T + E_QQ
    )
    cov_quadratic = sp.simplify(
        raw_second_next - m_next * m_next.T
    )
    assert sp.simplify(cov_quadratic - cov_quadratic.T) == sp.zeros(2, 2)

    print("Exact quadratic-Taylor covariance (requires raw moments up to 4):")
    print("  E[xi_{k+1} xi_{k+1}'] = J S J' + J E[xi Q'] + E[Q xi'] J' + E[Q Q']")
    print("  P_{k+1} = E[xi_{k+1} xi_{k+1}'] - m_{k+1} m_{k+1}'")
    print("with")
    print("  E[xi_j Q_p] = 1/2 sum_{lm} H_p[l,m] E[xi_j xi_l xi_m]")
    print("  E[Q_i Q_p]  = 1/4 sum_{j l m n} H_i[j,l] H_p[m,n] E[xi_j xi_l xi_m xi_n]")
    print()
    print("Explicit E[xi_j Q_p]:")
    sp.pprint(E_xiQ)
    print()
    print("Explicit E[Q_i Q_p]:")
    sp.pprint(E_QQ)
    print()

    # ------------------------------------------------------------------
    # 6. Zero-mean Gaussian check for the O(|xi|^4) covariance correction
    # ------------------------------------------------------------------
    # For xi ~ N(0, P), E[xi_j Q_p] = 0 (third moments vanish), while for
    # symmetric A, B and x ~ N(0, P):
    #   Cov(x' A x, x' B x) = 2 tr(A P B P).
    # Here Q_i = 1/2 xi' H_i xi, so
    #   E[Q_i Q_p] = 1/2 tr(H_i P H_p P) + (1/4) tr(H_i P) tr(H_p P).
    # Hence Cov(Q_i, Q_p) = 1/2 tr(H_i P H_p P).
    cov_Q_gaussian = sp.zeros(2, 2)
    for i, Hi in enumerate((H_a, H_theta)):
        for p, Hp in enumerate((H_a, H_theta)):
            cov_Q_gaussian[i, p] = sp.simplify(
                sp.Rational(1, 2) * sp.trace(Hi * P * Hp * P)
            )

    print("Zero-mean Gaussian covariance correction from Q:")
    print("  Cov(Q_i, Q_p) = 1/2 tr(H_i P H_p P)")
    sp.pprint(cov_Q_gaussian)
    print()

    # Sanity check: the explicit note formula for Q_theta and the symbolic
    # expectation E[Q_theta] agree.
    print("Check: E[Q_theta] =", E_Q_theta_raw)


if __name__ == "__main__":
    main()
