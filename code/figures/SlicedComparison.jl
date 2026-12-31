# SlicedComparison.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Quick sliced-diagnostics comparison of propagation methods on one orbit case.
# Self-contained: inlines the case data from Cases.jl (which pulls in CairoMakie).
#
# Design:
# - Ground truth: NSAMPLES Monte Carlo propagated step by step
# - Noise floor: an independent truth replica is compared against the truth,
#   so every metric can be read against what "perfect agreement" looks like
# - Methods are sampled (NSAMPLES samples) and compared to the truth with shared
#   projection directions and common random numbers, at every step
# - All comparisons happen in Euclidean (ECI) coordinates
#
# Configuration via environment variables:
#   SLICED_CASE   orbit index 1..3 (default 1: LEO)
#   SLICED_COV    covariance index 1..3 (default 1)
#   SLICED_HOURS  propagation horizon in hours (default 24)
#   SLICED_STEP   step size in hours (default 2)
#   SLICED_DRAG   1 to enable the drag scenario, 7-dim state (default 0)
#   SLICED_OUT    output HDF5 path (default: none, just prints)

using OrbitalUncertainty
using Distributions
using StaticArrays
using LinearAlgebra
using Random
using Statistics
using SatelliteToolbox: GM_EARTH

# ------------------------- case data (from Cases.jl) -------------------------
CASES_MEAN_MEE = [
    [6878e3, 0.001, 0.0, 0.471, 0.0, 0],
    [12028e3, 0, -0.74, 0.635, 0.0, 4.712],
    [12028e3, 0, -0.74, 0.635, 0.0, 1.57],
]
CASES_COV_RTN_SCALED = [
    [8.16e-12 0 0 0 0 0; 0 8.16e-12 0 0 0 0; 0 0 8.16e-12 0 0 0;
     0 0 0 8.16e-12 0 0; 0 0 0 0 8.16e-12 0; 0 0 0 0 0 8.16e-12],
    [1e-10 0 0 0 -5e-11 0; 0 2.5e-9 0 1.25e-9 0 0; 0 0 1e-10 0 0 0;
     0 1.25e-9 0 2.5e-9 0 0; -5e-11 0 0 0 1e-10 0; 0 0 0 0 0 1e-10],
    [1e-8 0 0 0 -9e-9 0; 0 1e-6 0 9e-7 0 0; 0 0 1e-8 0 0 0;
     0 9e-7 0 1e-6 0 0; -9e-9 0 0 0 1e-8 0; 0 0 0 0 0 1e-8],
]

function case_covariance(μ, Σ)
    rv = mee_to_euclid(μ..., GM_EARTH)
    r = rv[1:3]
    v = rv[4:6]
    n = cross(r, v)
    t = cross(n, r)
    ru = r / norm(r)
    nu = n / norm(n)
    tu = t / norm(t)
    R_3x3 = hcat(ru, tu, nu)
    R = [R_3x3 zeros(3, 3); zeros(3, 3) R_3x3]
    vorb = sqrt(GM_EARTH / norm(r))
    S = Diagonal([norm(r), norm(r), norm(r), vorb, vorb, vorb])
    return Symmetric(R * S * Σ * S' * R'), R
end

# ------------------------------- drag helpers --------------------------------
# Same convention as MahalanobisTest.jl: the extra log-beta dimension is last in
# Euclidean coordinates and inserted before the angular element in MEE ones.
const DRAG = get(ENV, "SLICED_DRAG", "0") == "1"
const DRAG_LOGβ_MEAN = log(5.0)
const DRAG_LOGβ_VAR = 0.09
const L_STATE = DRAG ? 7 : 6
const L_COORD = L_STATE

function with_drag(dist::MvNormal; mee = false)
    if !DRAG
        return dist
    end
    μ = mean(dist)
    P = Matrix(cov(dist))
    n = length(μ)
    if !mee
        return MvNormal(
            vcat(μ, DRAG_LOGβ_MEAN),
            cat(P, fill(DRAG_LOGβ_VAR, 1, 1); dims = (1, 2)),
        )
    end
    μ_new = vcat(μ[1:(end-1)], DRAG_LOGβ_MEAN, μ[end])
    P_new = zeros(n + 1, n + 1)
    P_new[1:(n-1), 1:(n-1)] .= P[1:(n-1), 1:(n-1)]
    P_new[1:(n-1), n+1] .= P[1:(n-1), n]
    P_new[n+1, 1:(n-1)] .= P[n, 1:(n-1)]
    P_new[n+1, n+1] = P[n, n]
    P_new[n, n] = DRAG_LOGβ_VAR
    return MvNormal(μ_new, P_new)
end

function newton_to_mee(v)
    if !DRAG
        return euclid_to_mee(v..., GM_EARTH)
    end
    mee = euclid_to_mee(v[SA[1, 2, 3, 4, 5, 6]]..., GM_EARTH)
    return SA[mee[SA[1, 2, 3, 4, 5]]..., v[end], mee[6]]
end

mee_to_newton(v) =
    !DRAG ? mee_to_euclid(v..., GM_EARTH) :
    SA[mee_to_euclid(v[SA[1, 2, 3, 4, 5]]..., v[end], GM_EARTH)..., v[6]]

# ------------------------------- experiment ---------------------------------
const NSAMPLES = 1000
const DELTA_T = 3600.0 * parse(Float64, get(ENV, "SLICED_STEP", "2"))
const END_T = 3600.0 * parse(Float64, get(ENV, "SLICED_HOURS", "24"))
const TOL = 1e-8
const NDIRS = 48
const MASTER_SEED = 20261211

const METHOD_NAMES = [
    "MC replica (noise floor)",
    "UT (eucl)",
    "STM (eucl)",
    "UT (MEE->EUCL)",
    "STM (MEE->EUCL)",
    "GVM :nodes",
    "GVM :ad",
]

method_rng(i, step) = MersenneTwister(MASTER_SEED + 1000 * step + i)

sample_eucl(dist::MvNormal, n, rng) = Matrix{Float64}(rand(rng, dist, n))

function sample_mee_to_eucl(dist::MvNormal, n, rng)
    samp = rand(rng, dist, n)
    return reduce(hcat, [mee_to_newton(s) for s in eachcol(samp)])
end

function sample_gvm_to_eucl(gvm, n, rng)
    samp = rand(rng, gvm, (n,))
    return reduce(hcat, [mee_to_newton(s) for s in samp])
end

# Total-variation flatness of a rank histogram column (0 = perfectly flat)
hist_tv(H_col, m) = 0.5 * sum(abs.(H_col ./ m .- 1 / length(H_col)))

function main()
    case_i = parse(Int, get(ENV, "SLICED_CASE", "1"))
    cov_i = parse(Int, get(ENV, "SLICED_COV", "1"))

    forces = DRAG ? (EARTH_FM_WITH_J2_TUPLE..., SimpleDragForce(1e-10, 6771e3, 8e4)) :
        EARTH_FM_WITH_J2_TUPLE
    fm = ForceModel(GM_EARTH, forces, Val(true))
    fmk = ForceModel(GM_EARTH, forces, Val(false))

    μ_mee = CASES_MEAN_MEE[case_i]
    Σ_eucl, _ = case_covariance(μ_mee, CASES_COV_RTN_SCALED[cov_i])
    μ_eucl = mee_to_euclid(μ_mee..., GM_EARTH)

    # Starting distributions
    starting_eucl = with_drag(MvNormal(μ_eucl, Matrix(Σ_eucl)))
    starting_mee = with_drag(
        ut_propagate(
            v -> euclid_to_mee(v..., GM_EARTH),
            μ_eucl,
            Matrix(Σ_eucl);
            α = 1e-1,
            equilibrate = true,
        );
        mee = true,
    )
    gvm0 = moment_match(starting_mee, L_COORD)

    # Ground truth MC, plus an independent replica as noise floor
    rng_truth = MersenneTwister(MASTER_SEED)
    truth = [SVector{L_STATE}(col) for col in eachcol(rand(rng_truth, starting_eucl, NSAMPLES))]
    truth_b = [SVector{L_STATE}(col) for col in eachcol(rand(rng_truth, starting_eucl, NSAMPLES))]

    # Method state carry-over
    μ_ut, P_ut = mean(starting_eucl), Matrix(cov(starting_eucl))
    μ_stm, P_stm = μ_ut, copy(P_ut)
    μ_utk, P_utk = mean(starting_mee), Matrix(cov(starting_mee))
    μ_stmk, P_stmk = μ_utk, copy(P_utk)
    gvm_nodes = gvm0
    gvm_ad = gvm0
    gvm_dead = Set{String}()

    # Shared projection directions (paired comparisons)
    dirs = slice_directions(L_STATE, NDIRS; rng = MersenneTwister(MASTER_SEED + 1))

    nsteps = Int(END_T ÷ DELTA_T)
    # metric[method, step]: [sw1, mean_shift, cov_rel, skew, kurt, p_med, p_bonf, tv]
    metrics = fill(NaN, length(METHOD_NAMES), 8, nsteps)

    for step = 1:nsteps
        t = DELTA_T * step
        truth = run_monte_carlo(fm, truth, DELTA_T; reltol = TOL, abstol = TOL)
        truth_b = run_monte_carlo(fm, truth_b, DELTA_T; reltol = TOL, abstol = TOL)
        mat_truth = reduce(hcat, truth)

        # Analytic methods, step by step
        ut_d = run_ut(fm, μ_ut, P_ut, DELTA_T; reltol = TOL, abstol = TOL, equilibrate = true)
        μ_ut, P_ut = mean(ut_d), Matrix(cov(ut_d))
        stm_d = run_stm(fm, μ_stm, P_stm, DELTA_T; reltol = TOL, abstol = TOL, equilibrate = true)
        μ_stm, P_stm = mean(stm_d), Matrix(cov(stm_d))
        utk_d = run_ut(fmk, μ_utk, P_utk, DELTA_T; reltol = TOL, abstol = TOL, α = 1e-1, equilibrate = true)
        μ_utk, P_utk = mean(utk_d), Matrix(cov(utk_d))
        stmk_d = run_stm(fmk, μ_stmk, P_stmk, DELTA_T; reltol = TOL, abstol = TOL, equilibrate = true)
        μ_stmk, P_stmk = mean(stmk_d), Matrix(cov(stmk_d))

        # GVM variants
        gvm_ok = Dict{String,Any}()
        if !("GVM :nodes" in gvm_dead)
            try
                gvm_nodes = run_gvm(fmk, gvm_nodes, DELTA_T, TOL, TOL; slopes = :nodes, refine = false)
                gvm_ok["GVM :nodes"] = gvm_nodes
            catch e
                @warn "GVM :nodes died" step
                push!(gvm_dead, "GVM :nodes")
            end
        end
        if !("GVM :ad" in gvm_dead)
            try
                gvm_ad = run_gvm(fmk, gvm_ad, DELTA_T, TOL, TOL; slopes = :ad, refine = false)
                gvm_ok["GVM :ad"] = gvm_ad
            catch e
                @warn "GVM :ad died" step
                push!(gvm_dead, "GVM :ad")
            end
        end

        # Sample every method in Euclidean space (common random numbers)
        model_mats = Dict{String,Matrix{Float64}}(
            "MC replica (noise floor)" => reduce(hcat, truth_b),
            "UT (eucl)" => sample_eucl(ut_d, NSAMPLES, method_rng(2, step)),
            "STM (eucl)" => sample_eucl(stm_d, NSAMPLES, method_rng(3, step)),
            "UT (MEE->EUCL)" => sample_mee_to_eucl(utk_d, NSAMPLES, method_rng(4, step)),
            "STM (MEE->EUCL)" => sample_mee_to_eucl(stmk_d, NSAMPLES, method_rng(5, step)),
        )
        for (name, g) in gvm_ok
            i = findfirst(==(name), METHOD_NAMES)
            model_mats[name] = sample_gvm_to_eucl(g, NSAMPLES, method_rng(i, step))
        end

        for (i, name) in enumerate(METHOD_NAMES)
            if name in gvm_dead
                continue
            end
            X = model_mats[name]
            r = compare_samples(X, mat_truth; dirs = dirs, n_perm = 300, rng = method_rng(99, step))
            tv = mean(hist_tv(r.rank_hist[:, j], NSAMPLES) for j = 1:NDIRS)
            metrics[i, :, step] = [
                r.sliced_w1,
                r.moments.mean_shift,
                r.moments.cov_rel_error,
                r.moments.skew_gap,
                r.moments.kurtosis_gap,
                r.ks.p_median,
                r.ks.p_min_bonferroni,
                tv,
            ]
        end

        @info "step done" t
    end

    # ------------------------------ summary ------------------------------
    colnames = ["sw1", "mshift", "covrel", "skew", "kurt", "p_med", "p_bonf", "tv"]
    println("\n=== Time-averaged | final-step metrics ===")
    println(rpad("method", 26), join(rpad.(colnames, 15), ""))
    for (i, name) in enumerate(METHOD_NAMES)
        parts = map(1:8) do k
            v_avg = mean(skipmissing(metrics[i, k, :]))
            v_end = metrics[i, k, end]
            avg = isnan(v_avg) ? "dead" : string(round(v_avg; sigdigits = 3))
            fin = isnan(v_end) ? "dead" : string(round(v_end; sigdigits = 3))
            rpad("$avg/$fin", 15)
        end
        println(rpad(name, 26), join(parts, ""))
    end

    println("\n=== sw1 trajectory ===")
    for (i, name) in enumerate(METHOD_NAMES)
        traj = [isnan(metrics[i, 1, s]) ? "dead" : string(round(metrics[i, 1, s]; sigdigits = 3)) for s = 1:nsteps]
        println(rpad(name, 26), traj)
    end

    out = get(ENV, "SLICED_OUT", "")
    if out != ""
        h5open(out, "w") do f
            f["metrics"] = metrics
            attrs(f)["methods"] = METHOD_NAMES
            attrs(f)["colnames"] = colnames
            attrs(f)["case"] = case_i
            attrs(f)["cov"] = cov_i
            attrs(f)["drag"] = DRAG
            attrs(f)["hours"] = END_T / 3600
            attrs(f)["step_hours"] = DELTA_T / 3600
            attrs(f)["nsamples"] = NSAMPLES
        end
        println("saved to $out")
    end

    return metrics
end

main()
