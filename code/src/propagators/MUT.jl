# MUT.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# An modification to the Unscented Transform, where the
# objective is making the covariance evolution more linear, inspired by
# Julier and Uhlmann's remark on negative kappa in
# "A New Method for the Nonlinear Transformation of Means
#  and Covariances in Filters and Estimators" (end of first page).
# 
# We compute the covariance around the central sigma point, instead of
# around the mean of sigma points as done in UT.jl, 


"""
    CorrectedLinearGaussian

Result of `run_ut_cl`: a Gaussian whose mean carries the accumulated 2nd-order
mean correction, together with the internal linearization state needed to
propagate further steps without feedback leaks.

Fields:
- `μ`: reported mean (linearization mean plus accumulated correction)
- `P`: covariance
- `μ_lin`: linearization mean (the state the covariance is propagated about)
- `C`: accumulated mean correction (a state-space offset)
"""
struct CorrectedLinearGaussian{M1<:AbstractVector,P<:AbstractMatrix,M2<:AbstractVector,M3<:AbstractVector}
    μ::M1
    P::P
    μ_lin::M2
    C::M3
end

Statistics.mean(d::CorrectedLinearGaussian) = d.μ
Statistics.cov(d::CorrectedLinearGaussian) = d.P

"""
    run_ut_cl(p::ForceModel, μ, P, Δt; reltol, abstol, α, κ, β, equilibrate)
    run_ut_cl(p::ForceModel, dist::CorrectedLinearGaussian, Δt; ...)

Corrected-linear UT propagation. The standard UT reconstructs the output
covariance about the 2nd-order-corrected mean, which injects a rank-1 term
(β - α²) c c' into the covariance (c = ½∇²f:P, the mean correction) and, for
step-by-step orbital propagation in sheared flows, ignites a quadratic
covariance blow-up: the local Hessian over-extrapolates the quasi-periodic
flow, c grows with P, and c c' grows with P².

The corrected-linear variant decouples mean and covariance:

- Sigma points are placed about the *linearization* state (μ_lin, P), never
  about the corrected mean.
- The covariance is reconstructed about the linearly propagated mean f(μ_lin):
  genuine 2nd-order scatter, no c c' leak, no placement leak.
- The 2nd-order mean correction is accumulated as a separately propagated
  offset C' = f(μ_lin + C) - f(μ_lin) + c (one extra trajectory per step) and
  reported as μ = f(μ_lin) + C, but never fed back into the propagation state.

The result keeps the UT's 2nd-order mean accuracy (which STM lacks) with the
STM's clean linear covariance, at the cost of one extra ODE trajectory per
step (N + 2 instead of N + 1 propagations).
"""
function ut_cl_propagate(
    f,
    μ_lin::AbstractVector{T},
    P::AbstractMatrix{T},
    C::AbstractVector{T},
    Δt;
    α = 1e-3,
    κ = 0,
    β = 2,
    equilibrate = false,
) where {T}
    sigma = SigmaVectors(μ_lin, P, α, κ, β; equilibrate = equilibrate)
    N = length(sigma.W)
    L = length(μ_lin)
    endpoints = Vector{SVector{L,T}}(undef, N + 1)

    Threads.@threads for i = 1:N
        endpoints[i] = f(sigma.χ[:, i], Δt)
    end

    # The extra sigma point, 
    endpoints[N+1] = f(μ_lin + C, Δt)

    # The central sigma-point
    μ_lin_end = endpoints[1]

    # The offset of the estimated mean (including high order effect) and
    # the central sigma-point
    c = sum(endpoints[i] * sigma.W[i] for i = 1:N) - μ_lin_end

    C_end = (endpoints[N+1] - μ_lin_end) + c

    dx = reduce(hcat, endpoints[1:N]) .- μ_lin_end
    Wf = [sigma.W0c; sigma.Wc[2:end]]
    P_end = equilibrate ? equilibrated_pdm(dx * Diagonal(Wf) * dx') :
        nearest_pd_matrix(dx * Diagonal(Wf) * dx')

    return CorrectedLinearGaussian(μ_lin_end + C_end, P_end, μ_lin_end, C_end)
end

function run_ut_cl(
    p::ForceModel,
    dist::CorrectedLinearGaussian,
    Δt;
    reltol = 1e-10,
    abstol = 1e-10,
    kwargs...,
)
    return ut_cl_propagate(
        (v, dt) -> propagate_orbit(p, v, dt, reltol = reltol, abstol = abstol),
        dist.μ_lin,
        dist.P,
        dist.C,
        Δt;
        kwargs...,
    )
end

function run_ut_cl(
    p::ForceModel,
    μ::AbstractVector{T},
    P::AbstractMatrix{T},
    Δt;
    kwargs...,
) where {T}
    return run_ut_cl(
        p,
        CorrectedLinearGaussian(μ, P, copy(μ), zero(μ)),
        Δt;
        kwargs...,
    )
end

function run_ut_cl(
    f,
    μ::AbstractVector{T},
    P::AbstractMatrix{T},
    Δt;
    kwargs...,
) where {T}
    return ut_cl_propagate(
        (v, dt) -> SVector{length(μ)}(f(v, dt)),
        μ,
        P,
        zeros(T, length(μ)),
        Δt;
        kwargs...,
    )
end
