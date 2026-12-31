# NLL.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Negative log-likelihood scoring helpers for distributions over columns of
# sample matrices.  The Gaussian case is evaluated through the squared
# Mahalanobis quadratic form plus the covariance normalisation; the Gauss-Von
# Mises case lives with the GVM density in GVM.jl.

using Statistics: mean
using LinearAlgebra: logdet
using Distributions: MvNormal, sqmahal

@inline _mean_q(q::Real) = q
@inline _mean_q(q::AbstractArray) = mean(q)

"""
    gaussian_nll_from_q(dist::MvNormal, q)

Mean negative log-likelihood of `dist` from already computed squared Mahalanobis
distances `q`:

    0.5 * (mean(q) + logdet(cov(dist)) + p * log(2π)).

`q` may be a scalar (single point) or a vector/array of distances.
"""
function gaussian_nll_from_q(dist::MvNormal, q)
    p = length(mean(dist))
    Σ = cov(dist)
    return 0.5 * (_mean_q(q) + logdet(Σ) + p * log(2π))
end

"""
    gaussian_nll(dist::MvNormal, X)

Mean negative log-likelihood of `dist` for the samples stored as columns of `X`
(or the negative log-density for a single vector `X`).
"""
function gaussian_nll(dist::MvNormal, X::AbstractMatrix)
    return gaussian_nll_from_q(dist, sqmahal(dist, X))
end

function gaussian_nll(dist::MvNormal, x::AbstractVector)
    return gaussian_nll_from_q(dist, sqmahal(dist, x))
end

"""
    nll(dist, X)

Mean negative log-likelihood of a distribution for sample columns of `X`.
Dispatches to `gaussian_nll` for `MvNormal` and `gvm_nll` for `GaussVonMises`.
"""
nll(dist::MvNormal, X::AbstractMatrix) = gaussian_nll(dist, X)
nll(dist::MvNormal, x::AbstractVector) = gaussian_nll(dist, x)
nll(dist::GaussVonMises, X::AbstractMatrix) = gvm_nll(dist, X)
