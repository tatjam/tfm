# UT.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Unscented Transform implementation for uncertainty propagation
# Notation from "The Unscented Kalman Filter for Nonlinear Estimation", 
#  Eric A. Wan and Rudolph van der Merwe.
#
# Note that we don't implement a full Kalman filter, merely the unscented transform part,
# as we do not intermediate corrections or anything like that.



"""
    SigmaVectors(χ, W, W0c)
"""
struct SigmaVectors{L,N,T<:Real}
    # L-dimensional, 2L+1 sigma points
    χ::SMatrix{L,N,T}
    # One weight for each sigma point
    W::SVector{N,T}
    # Additional weight for average sigma point
    W0c::T
end

"""
    SigmaVectors(μ, P, α, κ, β; equilibrate = false)

Generates the sigma-vectors and weights for an UT given the distribution mean
and covariance matrix, and scaling parameters α, κ and β.

With `equilibrate = true` the square root of `P` is computed in an equilibrated
space (see `equilibrated_sqrt`).
"""
function SigmaVectors(
    μ::AbstractVector{T},
    P::AbstractMatrix{T},
    α,
    κ,
    β;
    equilibrate = false,
) where {T}
    L = length(μ)
    N = 2 * L + 1
    χ = @MMatrix zeros(L, N)
    W = @MVector zeros(N)
    λ = α^2 * (L + κ) - L

    χ[:, 1] = μ
    W[1] = λ / (L + λ)

    # The "special" weight for mean propagation
    W0c = λ / (L + λ) + (1 - α^2 + β)

    S = if equilibrate
        D, r = equilibrated_sqrt((L + λ) * Matrix(P))
        D * r
    else
        sqrt((L + λ) * P)
    end

    # Symmetric L sigma-vectors
    for i = 2:(L+1)
        χ[:, i] = μ + S[:, i-1]
        χ[:, i+L] = μ - S[:, i-1]
        W[i] = 1 / (2 * (L + λ))
        W[i+L] = W[i]
    end
    return SigmaVectors{L,N,T}(SMatrix(χ), SVector(W), W0c)
end

"""
    ut_propagate_sigma(f, sigma::SigmaVectors; equilibrate = false) 

Propagates the sigma points given through f, returning the resulting normal
distribution.

With `equilibrate = true` the output covariance repair is done in an equilibrated
space (see `equilibrated_sqrt` and `equilibrated_pdm`).
"""
function ut_propagate_sigma(
    f,
    sigma::SigmaVectors{L,N,T};
    equilibrate = false,
) where {L,N,T}
    endpoints = Vector{SVector{L,T}}(undef, N)
    # The sigma-vectors are propagated through the non-linear function 
    Threads.@threads for i = 1:N
        endpoints[i] = f(sigma.χ[:, i])
    end

    # Mean is computed as simply the mean of all points
    μend = sum(endpoints[i] * sigma.W[i] for i = 1:N)
    # Covariance matrix can be computed from the deviation matrix, but we have to use 
    # the special weight for the mean point
    dx = reduce(hcat, endpoints) .- μend
    W = [sigma.W0c; sigma.W[2:end]]

    Pend = if equilibrate
        equilibrated_pdm(dx * Diagonal(W) * dx')
    else
        nearest_pd_matrix(dx * Diagonal(W) * dx')
    end

    return MvNormal(μend, Pend)
end

"""
    ut_propagate(f, μ, P; α, κ, β, equilibrate = false) 

Propagates a normal distribution through function f, and reconstruct the normal distribution
at the other side by means of the Unscented Transform.

With `equilibrate = true` both the sigma-point generation and the output
covariance repair are done in an equilibrated space (see `equilibrated_sqrt`
and `equilibrated_pdm`).
"""
function ut_propagate(
    f,
    μ::AbstractVector{T},
    P::AbstractMatrix{T};
    α = 1e-3,
    κ = 0,
    β = 2,
    equilibrate = false,
) where {T}
    sigma = SigmaVectors(μ, P, α, κ, β; equilibrate = equilibrate)
    return ut_propagate_sigma(f, sigma; equilibrate)
end

"""
    run_ut(p::ForceModel, μ, P, Δt; reltol, abstol, α, κ, β, equilibrate)

Runs the UT propagation for the given distribution, interval of time Δt,
and α, κ and β scaling parameters ("The Unscented Kalman Filter for Nonlinear Estimation").
Note this doesn't implement a full UKF, just the unscented transform part.

With `equilibrate = true` the covariance is equilibrated before any
eigendecomposition or Cholesky (see `ut_propagate`), which is required for
covariances mixing units of very different magnitude (e.g. MEE elements).

Returns the resulting multivariate normal distribution.
"""
function run_ut(
    p::ForceModel,
    μ::AbstractVector{T},
    P::AbstractMatrix{T},
    Δt;
    reltol = 1e-10,
    abstol = 1e-10,
    α = 1e-3,
    κ = 0,
    β = 2,
    equilibrate = false,
) where {T}
    return ut_propagate(
        v -> propagate_orbit(p, v, Δt, reltol = reltol, abstol = abstol),
        μ,
        P,
        α = α,
        κ = κ,
        β = β,
        equilibrate = equilibrate,
    )
end

