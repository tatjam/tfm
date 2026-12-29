# UTFeedback.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Separate local sigma-point error from sequential covariance feedback for
# the repository's J2 model in modified equinoctial elements (MEE).
#
# The "oracle" methods are restarted from the Monte Carlo mean/covariance at
# every step. They therefore measure one-step error without feedback. The
# sequential methods use their own previous output, as in an actual filter.
#
# Environment overrides for quick runs:
#   J2_NMC=500 J2_ORBITS=1 J2_STEPS_PER_ORBIT=4 \
#   J2_OUTPUT=/tmp/j2_feedback.csv julia --project=code -t12 code/figures/UTFeedback.jl
#
# Set J2_CLOSURE=true to add continuous no-resampling UT (NR_UT) and
# Gaussian-reset Monte Carlo (GR_MC). J2_NGRMC controls the latter's
# antithetic sample count.

using OrbitalUncertainty
using OrdinaryDiffEq
using SatelliteToolbox
using StaticArrays
using Distributions
using LinearAlgebra
using Statistics
using ForwardDiff
using Random
using Printf

const NMC = parse(Int, get(ENV, "J2_NMC", "4000"))
const NORBITS = parse(Int, get(ENV, "J2_ORBITS", "6"))
const STEPS_PER_ORBIT = parse(Int, get(ENV, "J2_STEPS_PER_ORBIT", "8"))
const OUTPUT = get(ENV, "J2_OUTPUT", joinpath(@__DIR__, "../../notes/ut/j2_feedback.csv"))
const SEED = parse(Int, get(ENV, "J2_SEED", "20261229"))
const COV_SCALE = parse(Float64, get(ENV, "J2_COV_SCALE", "1.0"))
const RUN_CLOSURE = parse(Bool, get(ENV, "J2_CLOSURE", "false"))
const NGRMC = parse(Int, get(ENV, "J2_NGRMC", "4000"))

# alpha=1, beta=0 gives the single-weight UT used in notes/ut.typ:
#   P_UT = M - c*c',   P_MUT = M = P_UT + c*c'.
# With six coordinates, kappa=-3 gives L+lambda=3, matching pure fourth
# moments along matrix-square-root axes to those of a Gaussian.
# The defaults can be overridden to test the library's alpha=1e-3, beta=2
# regime, where roundoff in the small mean correction can also be important.
const ALPHA = parse(Float64, get(ENV, "J2_ALPHA", "1.0"))
const KAPPA = parse(Float64, get(ENV, "J2_KAPPA", "-3.0"))
const BETA = parse(Float64, get(ENV, "J2_BETA", "0.0"))

const FM = get(ENV, "J2_FORCE", "j2") == "kepler" ?
    EARTH_FM_KEPLER : EARTH_FM_WITH_J2_KEPLER
const RTOL = 1e-10
const ATOL = 1e-10

"""Initial covariance from the moderate correlated RTN case in Cases.jl."""
function initial_mee_distribution()
    μ = Float64[6878e3, 0.001, 0.0, 0.471, 0.0, 0.0]

    # Moderate ground-observation covariance, scaled by orbital radius/speed.
    Σ = [
        1e-10 0 0 0 -5e-11 0
        0 2.5e-9 0 1.25e-9 0 0
        0 0 1e-10 0 0 0
        0 1.25e-9 0 2.5e-9 0 0
        -5e-11 0 0 0 1e-10 0
        0 0 0 0 0 1e-10
    ]

    rv = mee_to_euclid(μ..., GM_EARTH)
    r, v = rv[1:3], rv[4:6]
    ru = r / norm(r)
    nu = cross(r, v)
    nu /= norm(nu)
    tu = cross(nu, ru)
    R3 = hcat(ru, tu, nu)
    R = [R3 zeros(3, 3); zeros(3, 3) R3]
    vorb = sqrt(GM_EARTH / norm(r))
    S = Diagonal([norm(r), norm(r), norm(r), vorb, vorb, vorb])
    P_rv = R * S * Σ * S' * R'

    # A Gaussian linearization in MEE gives a correlated, physically scaled
    # initial covariance while keeping the dynamics experiment in one chart.
    J = ForwardDiff.jacobian(x -> euclid_to_mee(x..., GM_EARTH), rv)
    P = Symmetric(COV_SCALE * J * P_rv * J')

    a = μ[1] / (1 - μ[2]^2 - μ[3]^2)
    period = 2π * sqrt(a^3 / GM_EARTH)
    return μ, Matrix(P), period
end

"""Continuous trajectories with checkpoint output; no resampling."""
function propagate_checkpoints(samples, times)
    n = size(samples, 2)
    kcount = length(times)
    states = Array{Float64}(undef, 6, n, kcount)

    Threads.@threads for i = 1:n
        u0 = SVector{6,Float64}(samples[:, i])
        prob = ODEProblem(
            OrbitalUncertainty.force_model,
            u0,
            (zero(last(times)), last(times)),
            FM,
        )
        sol = solve(
            prob,
            Tsit5();
            saveat = collect(times),
            save_everystep = false,
            reltol = RTOL,
            abstol = ATOL,
        )
        length(sol.u) == kcount || error("Trajectory $i did not reach all checkpoints")
        for k = 1:kcount
            states[:, i, k] = sol.u[k]
        end
    end
    return states
end

function sample_moments(states)
    kcount = size(states, 3)
    μs = Vector{Vector{Float64}}(undef, kcount)
    Ps = Vector{Matrix{Float64}}(undef, kcount)
    for k = 1:kcount
        X = @view states[:, :, k]
        μs[k] = vec(mean(X; dims = 2))
        Ps[k] = Matrix(cov(X; dims = 2))
    end
    return μs, Ps
end

monte_carlo_truth(samples, times) = sample_moments(propagate_checkpoints(samples, times))

"""UT of the initial Gaussian only, with continuous sigma trajectories."""
function no_resampling_ut(μ0, P0, times)
    sigma = SigmaVectors(μ0, P0, ALPHA, KAPPA, BETA; equilibrate = true)
    states = propagate_checkpoints(Matrix(sigma.χ), times)
    kcount = length(times)
    μs = Vector{Vector{Float64}}(undef, kcount)
    Ps = Vector{Matrix{Float64}}(undef, kcount)
    Wf = [sigma.W0c; sigma.W[2:end]]
    for k = 1:kcount
        X = @view states[:, :, k]
        μs[k] = Vector(X * sigma.W)
        dx = X .- μs[k]
        raw = dx * Diagonal(Wf) * dx'
        Ps[k] = Matrix(equilibrated_pdm(Symmetric(raw)))
    end
    μs[1], Ps[1] = copy(μ0), copy(P0)
    return μs, Ps
end

"""One exact-Gaussian-closure step, approximated by antithetic Monte Carlo."""
function gaussian_mc_step(μ, P, Z, Δt)
    D, r = equilibrated_sqrt(P)
    samples = μ .+ (D * r) * Z
    n = size(samples, 2)
    endpoints = Matrix{Float64}(undef, 6, n)
    Threads.@threads for i = 1:n
        endpoints[:, i] = propagate_orbit(
            FM,
            SVector{6,Float64}(samples[:, i]),
            Δt;
            reltol = RTOL,
            abstol = ATOL,
        )
    end
    μend = vec(mean(endpoints; dims = 2))
    Pend = Matrix(cov(endpoints; dims = 2))
    return μend, Pend
end

"""Propagate one UT/MUT step. Return mean, covariance and mean correction c."""
function ut_mut_step(μ, P, Δt, method)
    sigma = SigmaVectors(μ, P, ALPHA, KAPPA, BETA; equilibrate = true)
    N = length(sigma.W)
    endpoints = Vector{SVector{6,Float64}}(undef, N)
    Threads.@threads for i = 1:N
        endpoints[i] = propagate_orbit(FM, sigma.χ[:, i], Δt; reltol = RTOL, abstol = ATOL)
    end

    μend = sum(endpoints[i] * sigma.W[i] for i = 1:N)
    central = endpoints[1]
    c = μend - central
    Wf = [sigma.W0c; sigma.W[2:end]]

    center = method == :UT ? μend : central
    dx = reduce(hcat, endpoints) .- center
    raw = dx * Diagonal(Wf) * dx'
    Pend = Matrix(equilibrated_pdm(Symmetric(raw)))
    return Vector(μend), Pend, Vector(c)
end

function cl_step(dist, Δt)
    return run_ut_cl(
        FM,
        dist,
        Δt;
        reltol = RTOL,
        abstol = ATOL,
        α = ALPHA,
        κ = KAPPA,
        β = BETA,
        equilibrate = true,
    )
end

scale_diag(P) = sqrt.(max.(diag(P), eps(Float64)))
scale_cov(A, s) = A ./ (s * s')
frobenius(A) = norm(vec(A))

function covariance_errors(P, Ptruth)
    s = scale_diag(Ptruth)
    return frobenius(scale_cov(P - Ptruth, s)) / frobenius(scale_cov(Ptruth, s))
end

function mean_error_sigma(μ, μtruth, Ptruth)
    return norm((μ - μtruth) ./ scale_diag(Ptruth))
end

function correction_stats(Put, Pmut, Ptruth, c)
    s = scale_diag(Ptruth)
    Δ = scale_cov(Ptruth - Put, s)
    C = scale_cov(c * c', s)
    alignment = dot(Δ, C) / (frobenius(Δ) * frobenius(C) + eps(Float64))
    eut = covariance_errors(Put, Ptruth)
    emut = covariance_errors(Pmut, Ptruth)
    improvement = (eut - emut) / (eut + eps(Float64))
    ccrel = frobenius(C) / frobenius(scale_cov(Ptruth, s))
    return alignment, improvement, ccrel
end

function blank_or_value(x)
    return x === nothing ? "" : @sprintf("%.17g", x)
end

function main()
    Random.seed!(SEED)
    μnom, Pnom, period = initial_mee_distribution()
    Δt = period / STEPS_PER_ORBIT
    times = collect(0.0:Δt:NORBITS*period)
    K = length(times)

    @info "J2 covariance-feedback experiment" NMC NGRMC RUN_CLOSURE NORBITS STEPS_PER_ORBIT COV_SCALE ALPHA KAPPA BETA period Δt OUTPUT
    @info "Initial standard deviations (p,f,g,h,k,L)" sqrt.(diag(Pnom))

    # Sample in an equilibrated space to avoid a Cholesky dominated by p [m].
    D, r = equilibrated_sqrt(Pnom)
    samples = μnom .+ (D * r) * randn(6, NMC)

    # Match every method to the actual sample moments at k=0, so sampling
    # error in the initial condition is not mistaken for propagation error.
    μ0 = vec(mean(samples; dims = 2))
    P0 = Matrix(cov(samples; dims = 2))

    @info "Propagating continuous Monte Carlo truth"
    truth_μ, truth_P = monte_carlo_truth(samples, times)

    methods = RUN_CLOSURE ? (:UT, :MUT, :CL_MUT, :NR_UT, :GR_MC) : (:UT, :MUT, :CL_MUT)
    seq_μ = Dict(m => Vector{Vector{Float64}}(undef, K) for m in methods)
    seq_P = Dict(m => Vector{Matrix{Float64}}(undef, K) for m in methods)
    oracle_μ = Dict(m => Vector{Vector{Float64}}(undef, K) for m in (:UT, :MUT))
    oracle_P = Dict(m => Vector{Matrix{Float64}}(undef, K) for m in (:UT, :MUT))
    oracle_c = Dict(m => Vector{Vector{Float64}}(undef, K) for m in (:UT, :MUT))

    for m in methods
        seq_μ[m][1], seq_P[m][1] = copy(μ0), copy(P0)
    end
    for m in (:UT, :MUT)
        oracle_μ[m][1], oracle_P[m][1] = copy(μ0), copy(P0)
        oracle_c[m][1] = zeros(6)
    end

    cl = CorrectedLinearGaussian(copy(μ0), copy(P0), copy(μ0), zeros(6))

    Z = nothing
    if RUN_CLOSURE
        iseven(NGRMC) || error("J2_NGRMC must be even for antithetic sampling")
        @info "Propagating continuous, no-resampling UT"
        seq_μ[:NR_UT], seq_P[:NR_UT] = no_resampling_ut(μ0, P0, times)

        # Antithetic samples have exactly zero standard-space mean. Whiten
        # them so their sample covariance is exactly I; otherwise reusing a
        # finite sample slightly changes P at every reset and manufactures
        # an accumulating covariance error. Common random numbers suppress
        # reset noise in the subsequent nonlinear quadrature.
        Zhalf = randn(6, NGRMC ÷ 2)
        Z = hcat(Zhalf, -Zhalf)
        Z = cholesky(Symmetric(cov(Z; dims = 2))).L \ Z
        seq_μ[:GR_MC][1], seq_P[:GR_MC][1] = copy(μ0), copy(P0)
    end

    rows = Vector{NamedTuple}(undef, 0)
    for k = 2:K
        Δtstep = times[k] - times[k-1]
        μu, Pu, _ = ut_mut_step(seq_μ[:UT][k-1], seq_P[:UT][k-1], Δtstep, :UT)
        μm, Pm, _ = ut_mut_step(seq_μ[:MUT][k-1], seq_P[:MUT][k-1], Δtstep, :MUT)
        cl = cl_step(cl, Δtstep)
        seq_μ[:UT][k], seq_P[:UT][k] = μu, Pu
        seq_μ[:MUT][k], seq_P[:MUT][k] = μm, Pm
        seq_μ[:CL_MUT][k] = Vector(mean(cl))
        seq_P[:CL_MUT][k] = Matrix(cov(cl))

        if RUN_CLOSURE
            μg, Pg = gaussian_mc_step(
                seq_μ[:GR_MC][k-1], seq_P[:GR_MC][k-1], Z, Δtstep,
            )
            seq_μ[:GR_MC][k], seq_P[:GR_MC][k] = μg, Pg
        end

        # Independent one-step transforms from the true previous moments.
        for m in (:UT, :MUT)
            μo, Po, co = ut_mut_step(truth_μ[k-1], truth_P[k-1], Δtstep, m)
            oracle_μ[m][k], oracle_P[m][k], oracle_c[m][k] = μo, Po, co
        end

        @info "Completed step" k = k - 1 time_orbits = times[k] / period
    end

    # Include k=0 in the CSV; its zero errors make the normalization explicit.
    for k = 1:K
        for m in methods
            push!(rows, (
                time_s = times[k], time_orbits = times[k] / period,
                method = String(m), oracle = false,
                rel_cov_error = covariance_errors(seq_P[m][k], truth_P[k]),
                mean_error_sigma = mean_error_sigma(seq_μ[m][k], truth_μ[k], truth_P[k]),
                p_std_m = sqrt(max(seq_P[m][k][1, 1], 0.0)),
                L_std_rad = sqrt(max(seq_P[m][k][6, 6], 0.0)),
                truth_p_std_m = sqrt(max(truth_P[k][1, 1], 0.0)),
                truth_L_std_rad = sqrt(max(truth_P[k][6, 6], 0.0)),
                mut_alignment = nothing,
                mut_rel_improvement = nothing,
                cc_rel = nothing,
            ))
        end
        for m in (:UT, :MUT)
            alignment, improvement, ccrel = correction_stats(
                oracle_P[:UT][k], oracle_P[:MUT][k], truth_P[k], oracle_c[:UT][k],
            )
            push!(rows, (
                time_s = times[k], time_orbits = times[k] / period,
                method = String(m), oracle = true,
                rel_cov_error = covariance_errors(oracle_P[m][k], truth_P[k]),
                mean_error_sigma = mean_error_sigma(oracle_μ[m][k], truth_μ[k], truth_P[k]),
                p_std_m = sqrt(max(oracle_P[m][k][1, 1], 0.0)),
                L_std_rad = sqrt(max(oracle_P[m][k][6, 6], 0.0)),
                truth_p_std_m = sqrt(max(truth_P[k][1, 1], 0.0)),
                truth_L_std_rad = sqrt(max(truth_P[k][6, 6], 0.0)),
                mut_alignment = alignment,
                mut_rel_improvement = improvement,
                cc_rel = ccrel,
            ))
        end
    end

    mkpath(dirname(OUTPUT))
    open(OUTPUT, "w") do io
        println(io, "time_s,time_orbits,method,oracle,rel_cov_error,mean_error_sigma,p_std_m,L_std_rad,truth_p_std_m,truth_L_std_rad,mut_alignment,mut_rel_improvement,cc_rel")
        for row in rows
            println(io, join((
                @sprintf("%.17g", row.time_s),
                @sprintf("%.17g", row.time_orbits),
                row.method,
                row.oracle,
                @sprintf("%.17g", row.rel_cov_error),
                @sprintf("%.17g", row.mean_error_sigma),
                @sprintf("%.17g", row.p_std_m),
                @sprintf("%.17g", row.L_std_rad),
                @sprintf("%.17g", row.truth_p_std_m),
                @sprintf("%.17g", row.truth_L_std_rad),
                blank_or_value(row.mut_alignment),
                blank_or_value(row.mut_rel_improvement),
                blank_or_value(row.cc_rel),
            ), ","))
        end
    end

    println("\nFinal-step covariance error (scaled Frobenius norm):")
    for m in methods
        e = covariance_errors(seq_P[m][end], truth_P[end])
        @printf("  method %-12s  %.6f\n", m, e)
    end
    for m in (:UT, :MUT)
        e = covariance_errors(oracle_P[m][end], truth_P[end])
        @printf("  oracle     %-6s  %.6f\n", m, e)
    end
    alignment, improvement, ccrel = correction_stats(
        oracle_P[:UT][end], oracle_P[:MUT][end], truth_P[end], oracle_c[:UT][end],
    )
    @printf("  final oracle MUT alignment=%.4f improvement=%.4f cc_rel=%.4g\n", alignment, improvement, ccrel)
    @info "Wrote results" OUTPUT
end

main()
