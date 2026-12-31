# STM.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# State Transition Matrix Gaussian uncertainty propagation.
# We use automatic differentation to build the state transition matrix, and use
# this matrix to update the statistical distribution

using ForwardDiff

"""
    run_stm(p::ForceModel, dist::Distribution, Δt; reltol=1e-10, abstol=1e-10, equilibrate=false)

Propagates the dynamics of the force model and builds the state transition
matrix (STM) by automatic differentiation. This STM, alongside the propagated
mean, is used to update the distribution, which is returned.

The mean is propagated with a plain real-valued `propagate_orbit` solve, and
the STM comes from a separate dual-number (ForwardDiff) solve. They used to be
computed in a single dual pass, but then the adaptive step-size controller sees
the epsilon (Jacobian) parts in its error norm and picks a different step
sequence than a real-only solve at the same tolerance, shifting the primal mean
by a tolerance-coupled (and P-independent, along-track) offset. Decoupled, the
mean is by construction exactly `propagate_orbit(mu, dt)`.

With `equilibrate = true` the propagated covariance has its negative eigen
values clamped in an scaled space (see `equilibrated_pdm`).
"""
function run_stm(
    p::ForceModel,
    μ::AbstractVector{T},
    P::AbstractMatrix{T},
    Δt;
    reltol = 1e-10,
    abstol = 1e-10,
    equilibrate = false,
) where {T}

    # Real-only solve for the mean: identical to a plain propagate_orbit call.
    μ_prop = propagate_orbit(p, μ, Δt; reltol = reltol, abstol = abstol)

    # Dual-number solve for the STM: not really a jacobian, the entire integration
    # is performed, so this is directly the state transition matrix.
    ϕ = ForwardDiff.jacobian(
        x -> propagate_orbit(p, x, Δt; reltol = reltol, abstol = abstol),
        μ,
    )

    Pend = if equilibrate
        equilibrated_pdm(ϕ * P * ϕ')
    else
        nearest_pd_matrix(ϕ * P * ϕ')
    end
    return MvNormal(μ_prop, Pend)
end
