# test_nll.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------

using Statistics: mean
using LinearAlgebra: logdet, I
using Distributions: MvNormal, logpdf
using Random: MersenneTwister

rng = MersenneTwister(123)

@testset "Gaussian NLL" begin
    μ = [1.0, -2.0, 0.5]
    Σ = [2.0 0.3 0.1; 0.3 1.0 -0.2; 0.1 -0.2 1.5]
    dist = MvNormal(μ, Σ)
    X = Matrix(rand(rng, dist, 500))

    # Average NLL must equal the mean of the negative logpdf values.
    @test gaussian_nll(dist, X) ≈ -mean(logpdf.(Ref(dist), eachcol(X))) rtol = 1e-10

    # From-q helper is consistent.
    q = sqmahal(dist, X)
    @test gaussian_nll_from_q(dist, q) ≈ gaussian_nll(dist, X) rtol = 1e-12

    # Single-point dispatch matches -logpdf.
    x = X[:, 1]
    @test gaussian_nll(dist, x) ≈ -logpdf(dist, x) rtol = 1e-12
    @test nll(dist, X) ≈ gaussian_nll(dist, X)
end

@testset "GVM NLL" begin
    n = 2
    P = [1.0 0.2; 0.2 0.8]
    μ = [0.3, -0.4]
    α = 0.5
    β = [0.1, -0.2]
    Γ = [0.01 0.0; 0.0 -0.02]
    κ = 3.0
    dist = GaussVonMises(μ, α, β, Γ, κ, P = P)

    X = reduce(hcat, rand(rng, dist, 300))
    value = gvm_nll(dist, X)
    @test isfinite(value)

    # Exact relation with the Mahalanobis-Von Mises quadratic distance:
    # NLL = 0.5 * mean(mahalanobis(x, dist))
    #       + 0.5 logdet(P) + n/2 log(2π) + log(2π I0(κ))
    expected =
        0.5 * mean(mahalanobis(x, dist) for x in eachcol(X)) +
        0.5 * logdet(P) + (n / 2) * log(2π) + log(2π) + log(besselix(0, κ))
    @test value ≈ expected rtol = 1e-10

    # Large κ must use the asymptotic normalisation without throwing.
    dist_huge = GaussVonMises(μ, α, β, Γ, 1e14, P = P)
    @test isfinite(gvm_nll(dist_huge, X))
    @test nll(dist, X) ≈ value
end
