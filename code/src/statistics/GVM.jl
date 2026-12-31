# GVM.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Gauss Von-Mises distribution implementation, a natural representation
# for uncertainty in MEE coordinates. We use notation as defined in
# "Gauss von Mises Distribution for Improved Uncertainty Realism in
#  Space Situational Awareness", Joshua T. Horwood and Aubrey B. Poore, 2014.
# 
# For pure keplerian coordinates (a, e, i, ω, Ω, ν), this distribution is also
# appropriate, but careful choice of i = ω = Ω = 0 has to be done if these
# coordinates are to be considered Gaussian.



# At this point we are pretty much a delta function, this is the limit for fitted
# Von Mises so they don't cause numerical issues
κ_MAX = 1e14

# For κ above this, it's sampled as a normal to avoid numerical issues
κ_GAUSS = 1e9

# For κ below this, it's clamped. For our purposes, it's already uniform
κ_MIN = 1e-3

struct GaussVonMises{
    T<:Real,
    V1<:AbstractVector{T},
    V2<:AbstractVector{T},
    MG<:AbstractMatrix{T},
    MA<:AbstractMatrix{T},
}
    # μ mean vector for the Gaussian in Euclidean space
    μ::V1
    # α mean vector for the Von Mises (scalar)
    α::T
    # β is a 1-form: ℝⁿ -> ℝ, acting on vectors via dot(β, v)
    β::V2
    # Γ is a symmetric bilinear form
    Γ::Symmetric{T,MG}
    # κ is a scalar that shapes the Von Mises transform
    κ::T
    # A is the lower Cholesky factor of P
    A::LowerTriangular{T,MA}
end

"""
    GaussVonMises(μ, α, β, Γ, κ; P or A)

Create a Gauss Von Mises distribution for n Euclidean dimensions and a single angular dimension.
You may pass either the covariance matrix P, or the pre-factored lower triangular matrix A = cholesky(P).L
The distribution is defined as N(μ, P) × VM(α + β'z + 1/2 z'Γz, κ). A z = x - μ,
where A is the lower triangular Cholesky decomposition of P, and:

     μ is a n dimensional vector representing the mean of the Euclidean elements
     P is a n×n matrix representing the covariance of the Euclidean elements. It's thus symmetric and positive definite.
     α is a real number representing the "angular mean" of the angular element
     β is a n dimensional vector capturing the linear correlation between the euclidean elements and the angular element
     Γ is a n×n matrix used as a quadratic form to tune the shape of the distribution.
     κ is a real number representing the angular concentration of the distribution.

The distribution assigns probabilities to a random tuple (x, θ), where x is the euclidean random variable and θ is the angular random variable.
    
"""
function GaussVonMises(μ, α, β, Γ, κ; P = nothing, A = nothing)
    if !isnothing(P)
        A = LowerTriangular(cholesky(Symmetric(P)).L)
    elseif isnothing(A)
        error("Must provide either P or A")
    end
    GaussVonMises(μ, α, β, Symmetric((Γ + Γ') / 2), κ, A)
end

"""
    decanonicalize(dist, v)

Transforms a random vector distributed under a canonical GVM (i.e. GVM(0, I, 0, 0, 0, κ)) to its corresponding non-canonical GVM dist, with same κ.

The vector is of the form [euclidean part..., angular value]!
"""
function decanonicalize(dist::GaussVonMises, v::AbstractVector)
    ceuc = @view v[1:(end-1)]
    cang = v[end]

    euc = dist.μ + dist.A * ceuc
    ang = cang + dist.α + dot(dist.β, ceuc) + 0.5 * dot(ceuc, dist.Γ, ceuc)

    return SA[euc..., ang]
end

"""
    rand(rng, d::GaussVonMises)

Sample a GaussVonMises distribution, returning the [x...; θ] sample
"""
function Base.rand(rng::AbstractRNG, d::GaussVonMises)
    # z is distributed as N(0, Id), thus is in our "canonical" space
    z = randn(rng, eltype(d.μ), length(d.μ))
    # x is distributed as N(μ, P), using A to go from canonical to real coordinates
    x = d.μ + d.A * z

    # θ is constructed from α, the action of β on z, and the action of Γ in z
    Θ = d.α + dot(z, d.β) + 0.5 * dot(z, d.Γ, z)

    κ = clamp(d.κ, κ_MIN, κ_MAX)

    # Note: Distributions.jl VonMises is always centered on the mean, so
    # we "unwrap" so it lives on [-π, π)
    
    # Note the fallback to Gaussian as VonMises sampling becomes finicky at small κ
    vm = κ > κ_GAUSS ? Θ + randn(rng) / sqrt(κ) : rand(rng, VonMises(Θ, κ))
    return SA[x...; vm]
end

function Base.rand(rng::AbstractRNG, d::GaussVonMises, dims::NTuple{N,Int}) where {N}
    return reshape([rand(rng, d) for _ = 1:prod(dims)], dims)
end

"""
    mahalanobis(x, dist)

Computes the Mahalanobis-Von Mises distance of the point x = [euclidean; θ] to the distribution:
    (x-μ)ᵀP⁻¹(x-μ) + 4κ sin²(0.5 (θ - dist.θ(x)))

Implemented for efficiency as
    zᵀz + 4κ sin² (0.5 (θ - dist.θ(z)))

Essentially, the sum of euclidean distance in canonical space (to the origin) and chord distance in
the angular coordinate, weighted by κ.
"""
function mahalanobis(x::AbstractVector, dist::GaussVonMises)
    deuclid = x[1:(end-1)] - dist.μ
    z = dist.A \ deuclid

    expected_ang = dist.α + dot(dist.β, z) + 0.5 * dot(z, dist.Γ, z)
    ϕ = x[end] - expected_ang

    return canon_mahalanobis(z, ϕ, dist.κ)
end

function canon_mahalanobis(z::AbstractVector, ϕ::Real, κ::Real)
    # Alternative way to cheaply compute (x-μ)ᵀ(AAᵀ)⁻¹(x-μ)
    # z = A⁻¹ (x-μ), thus
    # zᵀz = (x-μ)ᵀ A⁻ᵀ A⁻¹ (x-μ) = (x-μ)ᵀ(AAᵀ)⁻¹(x-μ)
    euclid_term = dot(z, z)
    t1 = sin(0.5 * ϕ)

    # Types naturally promote here without needing T(4.0)
    ang_term = 4 * κ * t1 * t1

    return euclid_term + ang_term
end

# log density at θ = 0 of VonMises(0, κ), stable for huge κ.  The
# asymptotic branch avoids SpecialFunctions' AMOS error for large arguments.
function log_vonmises_at_zero(κ)
    if κ > 1e5
        invκ = inv(κ)
        series = 1 + invκ / 8 + 9 * invκ^2 / 128 +
                 225 * invκ^3 / 3072 + 11025 * invκ^4 / 98304
        log_besselix = -0.5 * log(2π * κ) + log(series)
        return -log_besselix - log(2π)
    end
    return logpdf(VonMises(0.0, κ), 0.0)
end

"""
    gvm_nll(dist, samples)

Mean negative log-likelihood of a Gauss-Von Mises distribution for the sample
columns of `samples` (each column is `[euclidean...; θ]`).  The joint density is
the product of the Gaussian density of the Euclidean part and the conditional
von Mises density of the angular part.
"""
function gvm_nll(dist::GaussVonMises, mat::AbstractMatrix)
    n = length(dist.μ)
    logdetA = sum(log, diag(dist.A))
    κ = clamp(dist.κ, 1e-12, κ_MAX)
    logvm0 = log_vonmises_at_zero(κ)
    lp = 0.0
    for x in eachcol(mat)
        z = dist.A \ (x[1:(end - 1)] .- dist.μ)
        θ = dist.α + dot(z, dist.β) + 0.5 * dot(z, dist.Γ, z)
        δ = x[end] - θ
        lp += -0.5 * dot(z, z) - (n / 2) * log(2π) - logdetA +
              logvm0 - 2κ * sin(0.5 * δ)^2
    end
    return -lp / size(mat, 2)
end

"""
    resultant_to_kappa(target)

Concentration κ of a Von Mises whose Bessel ratio I₁(κ)/I₀(κ) equals the
resultant length `target`.
"""
function resultant_to_kappa(target)
    target = clamp(target, 0.0, 1.0)
    if target < 0.999
        return find_zero(
            κ -> besselix(1, κ) / besselix(0, κ) - target,
            (0.0, 1e3),
            Roots.Brent(),
        )
    end
    # Asymptotic approx, exact for target > 0.999 according to Mathematica
    return min(0.5 / (1.0 - target), κ_MAX)
end

"""
    moment_match(dist::MvNormal, ang)

Performs moment matching on the given multi-variate normal distribution, whose given coordinate is assumed
to be angular and in radians, to the closest Gauss Von Mises.
"""
function moment_match(dist::MvNormal, ang)
    p_full = cov(dist)

    # The euclidean part of the covariance, excluding rows / cols which involve
    # the angular part 
    p_e = p_full[Not(ang), Not(ang)]
    a_e = LowerTriangular(cholesky(Symmetric(p_e)).L)

    # Angular-euclidean coupling vector (as col vector)
    γ = p_full[Not(ang), ang]
    # Angular dispersion itself
    σ2 = p_full[ang, ang]

    # Angular mean
    α = mean(dist)[ang]
    # Euclidean mean
    μ_e = mean(dist)[Not(ang)]

    # The matched GVM coupling vector
    β = a_e \ γ
    β2 = dot(β, β)

    # Mathematically β² - σ² < 0, but clamp to prevent
    # floating point errors
    v = 0.5 * (β2 - σ2)
    v = min(v, -1e-16)
    # The wanted value of I₁/I₀(κ)
    target = exp(v)

    κ = resultant_to_kappa(target)

    GaussVonMises(μ_e, α, β, zeros(length(μ_e), length(μ_e)), κ; A = a_e)
end
