# PDM.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Utils for computing positive definite matrices


"""
    nearest_pd_matrix(mat)

Obtains the nearest positive definite matrix to mat, by clamping the eigen values.

WARNING: Badly behaved if mat has both large and very small eigenvalues.
"""
function nearest_pd_matrix(mat)
    λ, V = eigen(Symmetric(mat))
    # minλ = 1e-6 * maximum(λ)
    minλ = eps(eltype(mat)) * maximum(λ)

    for λi in λ
        if λi < minλ
            @warn "Very small eigen value $(λi) clamped to $(minλ)"
        end
    end
    return Symmetric(V * Diagonal(max.(λ, minλ)) * V')
end

"""
    equilibrated_sqrt(P; λmin = nothing)

Return D and r, with `S = Dr => S * S' ≈ P`, using a scaled space defined as a scaling of the
coordinate axes by their standard deviations (if P is a covariance matrix) to improve
numerical precision.

If λmin is not given, uses a small numerically meaningful minimum value, chosen to be
a bit above the numerical tolerance of the eigen value decomposition precision.

"""
function equilibrated_sqrt(P::AbstractMatrix; λmin = nothing)
    s = sqrt.(max.(diag(P), 0.0))
    # If any element is zero or negative, keep it unscaled
    s = map(x -> x > 0 ? x : one(x), s)

    D = Diagonal(s)
    # The left division by D is scaling of the rows, and the right division of the
    # columns. Thus, C = D⁻¹ P D⁻¹ and P = D C D
    C = Symmetric(D \ Matrix(P) / D)
    F = eigen(C)

    tol = something(λmin, 10 * size(C, 1) * eps(float(eltype(C))) * maximum(F.values))

    λ = max.(F.values, tol)

    # Then C = r * rᵀ 
    r = F.vectors * Diagonal(sqrt.(λ))
    # thus (D * r) (D * r)ᵀ = D C D = P
    return D, r
end

"""
    equilibrated_pdm(raw; λmin = nothing)

Builds a `PDMat` from a covariance matrix `raw`, by clamping its negative eigen-values
in a scaled space to guarantee better numerical behavior.

If λmin is not given, uses a small numerically meaningful minimum value, chosen to be
a bit above the numerical tolerance of the eigen value decomposition precision.
"""
function equilibrated_pdm(raw::AbstractMatrix; λmin = nothing)
    D, r = equilibrated_sqrt(raw; λmin = λmin)
    # The restored P matrix cholesky factor, computing cholesky of the scaled matrix
    L_full = D * Matrix(cholesky(r * r').L)
    # By definition of Cholesky factoring
    # P_restore = L_full * L_full'
    return PDMat(Symmetric(L_full * L_full'), Cholesky(L_full, 'L', 0))
end
