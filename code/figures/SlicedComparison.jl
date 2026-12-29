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
#   SLICED_MAX_COV_TRACE  trace(P) above which a method is killed (default 1e20)
#   SLICED_METHOD_TIMEOUT per-method wall-clock budget in seconds (default 900, 0 = off)
#   SLICED_TOL      ODE reltol/abstol for every propagation (default 1e-8)
#   SLICED_UT_ALPHA alpha for UT (eucl) (default 0.1; MEE UT also uses 0.1)
#   SLICED_NREPLICA number of independent noise-floor replicas (default 1).
#   Each is propagated and scored against the truth separately; CampaignSummary
#   reports the floor as a range across them. A single replica is ONE random
#   draw of Monte-Carlo noise, which is why methods can score below it.
#   SLICED_NPERM    permutations per KS test (default 1000; the Bonferroni floor
#                   is NDIRS/(NPERM+1), so >= 959 is needed to reach p = 0.05)

using OrbitalUncertainty
using Distributions
using StaticArrays
using LinearAlgebra
using Random
using Statistics
using HDF5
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
const NSAMPLES = parse(Int, get(ENV, "SLICED_NSAMPLES", "1000"))
const DELTA_T = 3600.0 * parse(Float64, get(ENV, "SLICED_STEP", "2"))
const END_T = 3600.0 * parse(Float64, get(ENV, "SLICED_HOURS", "24"))
const TOL = parse(Float64, get(ENV, "SLICED_TOL", "1e-8"))
# Alpha of the Euclidean UT. The MEE-space UT uses the same value in this
# campaign driver; both can be overridden through SLICED_UT_ALPHA.
const UT_ALPHA = parse(Float64, get(ENV, "SLICED_UT_ALPHA", "0.1"))
const REPLICA_COUNT = parse(Int, get(ENV, "SLICED_NREPLICA", "1"))
const NDIRS = 48
const MASTER_SEED = 20261211
# Permutation count for the per-slice KS tests. With NDIRS directions the
# Bonferroni-adjusted p can never fall below NDIRS/(NPERM+1); NDIRS = 48 needs
# NPERM >= 959 for that floor to reach 0.05.
const NPERM = parse(Int, get(ENV, "SLICED_NPERM", "1000"))

# Diagnostics: wall-clock bookkeeping so a redirected log shows progress.
const T_START = time()
elapsed_s() = round(time() - T_START; digits = 1)

# Early-death guard: a method whose state goes non-finite or whose covariance
# inflates absurdly (e.g. the Euclidean UT blow-up) is dropped for the rest of
# the run instead of being re-propagated every step. A per-method wall-clock
# budget (checked after the call returns) also drops methods whose completed
# step was pathologically slow; Julia cannot interrupt a running ODE solve.
const MAX_COV_TRACE = parse(Float64, get(ENV, "SLICED_MAX_COV_TRACE", "1e20"))
const METHOD_TIME_BUDGET = parse(Float64, get(ENV, "SLICED_METHOD_TIMEOUT", "900"))

function sane_gaussian(d)
    μ = mean(d)
    P = Matrix(cov(d))
    return all(isfinite, μ) && all(isfinite, P) && tr(Symmetric(P)) <= MAX_COV_TRACE
end

function sane_gvm(g)
    return all(isfinite, g.μ) && isfinite(g.α) && all(isfinite, g.β) &&
        all(isfinite, Matrix(g.Γ)) && isfinite(g.κ) && all(isfinite, Matrix(g.A))
end

function try_method!(dead, step, label, block, isvalid)
    label in dead && return nothing
    println(stderr, "[step $step] $label: start (t=$(elapsed_s())s)")
    flush(stderr)
    t0 = time()
    try
        out = block()
        secs = round(time() - t0; digits = 2)
        if out === nothing || !isvalid(out)
            push!(dead, label)
            DEAD_REASON[label] = "invalid state"
            println(stderr, "[step $step] $label: DEAD (invalid state, $(secs)s)")
            flush(stderr)
            return nothing
        end
        if METHOD_TIME_BUDGET > 0 && secs > METHOD_TIME_BUDGET
            push!(dead, label)
            DEAD_REASON[label] = "time budget exceeded"
            println(stderr, "[step $step] $label: DEAD (time budget exceeded, $(secs)s)")
            flush(stderr)
            return nothing
        end
        println(stderr, "[step $step] $label: done in $(secs)s (t=$(elapsed_s())s)")
        flush(stderr)
        return out
    catch e
        push!(dead, label)
        DEAD_REASON[label] = sprint(showerror, e)
        println(stderr, "[step $step] $label: DEAD after $(round(time() - t0; digits = 2))s: $(DEAD_REASON[label])")
        flush(stderr)
        return nothing
    end
end

# Noise-floor replicas get their own metric rows so the floor can be reported
# as a distribution across independent draws rather than one random draw.
const METHOD_NAMES = vcat(
    [j == 1 ? "MC replica (noise floor)" : "MC replica #$j (noise floor)" for j = 1:REPLICA_COUNT],
    [
    "UT (eucl)",
    "STM (eucl)",
    "UT (MEE->EUCL)",
    "STM (MEE->EUCL)",
    "GVM :nodes",
    "GVM :ad",
    "GVM :nodes κ match",
    "GVM :nodes Γ=0",
    "GVM :nodes κ match Γ=0",
    ]
)

# Common random numbers: every method is sampled with the SAME seed at a
# given step (the argument i is kept for call-site compatibility but ignored),
# so cross-method differences are paired, not confounded by sampling noise.
method_rng(i, step) = MersenneTwister(MASTER_SEED + 1000 * step)

sample_eucl(dist::MvNormal, n, rng) = Matrix{Float64}(rand(rng, dist, n))

function sample_mee_to_eucl(dist::MvNormal, n, rng)
    samp = rand(rng, dist, n)
    return reduce(hcat, [mee_to_newton(s) for s in eachcol(samp)])
end

function sample_gvm_to_eucl(gvm, n, rng)
    samp = rand(rng, gvm, (n,))
    return reduce(hcat, [mee_to_newton(s) for s in samp])
end

# A method can pass its own sanity check and still fail while being sampled
# (e.g. MvNormal on a non-PD CL covariance, or mee_to_newton on a wild sample
# with negative p). That must kill only the method, never the whole run.
function safe_sample!(dead, step, label, thunk)
    label in dead && return nothing
    try
        return thunk()
    catch e
        push!(dead, label)
        DEAD_REASON[label] = sprint(showerror, e)
        println(stderr, "[step $step] $label: DEAD while sampling: $(DEAD_REASON[label])")
        flush(stderr)
        return nothing
    end
end

# Why each dead method died (first reason wins); persisted to the HDF5 attrs
# so CampaignSummary can distinguish a failed method from a surviving one.
const DEAD_REASON = Dict{String,String}()

# Total-variation flatness of a rank histogram column (0 = perfectly flat)
hist_tv(H_col, m) = 0.5 * sum(abs.(H_col ./ m .- 1 / length(H_col)))

# Write the metrics array + metadata; called after every step so that an
# interrupted run keeps the results computed so far.
function write_h5(path, metrics, case_i, cov_i)
    colnames = ["sw1", "mshift", "covrel", "skew", "kurt", "p_med", "p_bonf", "tv"]
    h5open(path, "w") do f
        f["metrics"] = metrics
        attrs(f)["methods"] = METHOD_NAMES
        attrs(f)["colnames"] = colnames
        attrs(f)["case"] = case_i
        attrs(f)["cov"] = cov_i
        attrs(f)["drag"] = DRAG
        attrs(f)["hours"] = END_T / 3600
        attrs(f)["step_hours"] = DELTA_T / 3600
        attrs(f)["nsamples"] = NSAMPLES
        dead_names = String[]
        dead_reasons = String[]
        for name in METHOD_NAMES
            if haskey(DEAD_REASON, name)
                push!(dead_names, name)
                push!(dead_reasons, DEAD_REASON[name])
            end
        end
        if !isempty(dead_names)
            attrs(f)["dead_names"] = dead_names
            attrs(f)["dead_reasons"] = dead_reasons
        end
    end
    return nothing
end

function main()
    case_i = parse(Int, get(ENV, "SLICED_CASE", "1"))
    cov_i = parse(Int, get(ENV, "SLICED_COV", "1"))

    out_path = get(ENV, "SLICED_OUT", "")
    println(stderr, "SlicedComparison start: case=$case_i cov=$cov_i drag=$DRAG nsamples=$NSAMPLES replicas=$REPLICA_COUNT hours=$(END_T / 3600) step=$(DELTA_T / 3600)h nsteps=$(Int(END_T ÷ DELTA_T)) nperm=$NPERM t=$(elapsed_s())s")
    flush(stderr)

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
    # Independent noise-floor replicas, drawn sequentially from the same
    # stream (so the run stays reproducible and R = 1 matches the old runs).
    truth_bs = [
        [SVector{L_STATE}(col) for col in eachcol(rand(rng_truth, starting_eucl, NSAMPLES))]
        for _ = 1:REPLICA_COUNT
    ]

    # Method state carry-over
    μ_ut, P_ut = mean(starting_eucl), Matrix(cov(starting_eucl))
    μ_stm, P_stm = μ_ut, copy(P_ut)
    μ_utk, P_utk = mean(starting_mee), Matrix(cov(starting_mee))
    μ_stmk, P_stmk = μ_utk, copy(P_utk)
    gvm_nodes = gvm0
    gvm_ad = gvm0
    gvm_kmatch = gvm0
    gvm_g0 = gvm0
    gvm_kg0 = gvm0
    dead = Set{String}()
    ut_d = nothing
    stm_d = nothing
    utk_d = nothing
    stmk_d = nothing

    # Shared projection directions (paired comparisons)
    dirs = slice_directions(L_STATE, NDIRS; rng = MersenneTwister(MASTER_SEED + 1))

    # Fixed reference scales for the sliced metric. Random unit directions
    # applied to raw coordinates are dominated by position (metres): velocity
    # (m/s) is ~1e-3 and log-beta even smaller in numeric size, so velocity and
    # drag errors barely register. Scale each block by the case's orbital
    # radius / circular speed (1 for log-beta) so slices see all coordinates.
    r0 = norm(μ_eucl[1:3])
    vorb = sqrt(GM_EARTH / r0)
    REF = DRAG ? SA[r0, r0, r0, vorb, vorb, vorb, 1.0] :
        SA[r0, r0, r0, vorb, vorb, vorb]

    nsteps = Int(END_T ÷ DELTA_T)
    # metric[method, step]: [sw1, mean_shift, cov_rel, skew, kurt, p_med, p_bonf, tv]
    metrics = fill(NaN, length(METHOD_NAMES), 8, nsteps)

    for step = 1:nsteps
        t = DELTA_T * step
        step_t0 = time()
        println(stderr, "[step $step/$nsteps] t=$(t / 3600)h start (t=$(elapsed_s())s)")
        flush(stderr)

        truth_t0 = time()
        truth = run_monte_carlo(fm, truth, DELTA_T; reltol = TOL, abstol = TOL)
        truth_bs = [
            run_monte_carlo(fm, tb, DELTA_T; reltol = TOL, abstol = TOL) for tb in truth_bs
        ]
        mat_truth = reduce(hcat, truth)
        truth_s = round(time() - truth_t0; digits = 2)

        # Analytic methods, step by step
        analytic_t0 = time()
        d = try_method!(dead, step, "UT (eucl)",
            () -> run_ut(fm, μ_ut, P_ut, DELTA_T; reltol = TOL, abstol = TOL, α = UT_ALPHA, equilibrate = true),
            sane_gaussian)
        if d !== nothing
            ut_d = d
            μ_ut, P_ut = mean(ut_d), Matrix(cov(ut_d))
        end
        d = try_method!(dead, step, "STM (eucl)",
            () -> run_stm(fm, μ_stm, P_stm, DELTA_T; reltol = TOL, abstol = TOL, equilibrate = true),
            sane_gaussian)
        if d !== nothing
            stm_d = d
            μ_stm, P_stm = mean(stm_d), Matrix(cov(stm_d))
        end
        d = try_method!(dead, step, "UT (MEE->EUCL)",
            () -> run_ut(fmk, μ_utk, P_utk, DELTA_T; reltol = TOL, abstol = TOL, α = 1e-1, equilibrate = true),
            sane_gaussian)
        if d !== nothing
            utk_d = d
            μ_utk, P_utk = mean(utk_d), Matrix(cov(utk_d))
        end
        d = try_method!(dead, step, "STM (MEE->EUCL)",
            () -> run_stm(fmk, μ_stmk, P_stmk, DELTA_T; reltol = TOL, abstol = TOL, equilibrate = true),
            sane_gaussian)
        if d !== nothing
            stmk_d = d
            μ_stmk, P_stmk = mean(stmk_d), Matrix(cov(stmk_d))
        end
        analytic_s = round(time() - analytic_t0; digits = 2)

        # GVM variants
        gvm_t0 = time()
        gvm_ok = Dict{String,Any}()
        g = try_method!(dead, step, "GVM :nodes",
            () -> run_gvm(fmk, gvm_nodes, DELTA_T, TOL, TOL; slopes = :nodes, refine = false),
            sane_gvm)
        if g !== nothing
            gvm_nodes = g
            gvm_ok["GVM :nodes"] = gvm_nodes
        end
        g = try_method!(dead, step, "GVM :ad",
            () -> run_gvm(fmk, gvm_ad, DELTA_T, TOL, TOL; slopes = :ad, refine = false),
            sane_gvm)
        if g !== nothing
            gvm_ad = g
            gvm_ok["GVM :ad"] = gvm_ad
        end
        g = try_method!(dead, step, "GVM :nodes κ match",
            () -> run_gvm(fmk, gvm_kmatch, DELTA_T, TOL, TOL; slopes = :nodes, refine = false, kappa = :matched),
            sane_gvm)
        if g !== nothing
            gvm_kmatch = g
            gvm_ok["GVM :nodes κ match"] = gvm_kmatch
        end
        g = try_method!(dead, step, "GVM :nodes Γ=0",
            () -> run_gvm(fmk, gvm_g0, DELTA_T, TOL, TOL; slopes = :nodes, refine = false, ablate = :gamma),
            sane_gvm)
        if g !== nothing
            gvm_g0 = g
            gvm_ok["GVM :nodes Γ=0"] = gvm_g0
        end
        g = try_method!(dead, step, "GVM :nodes κ match Γ=0",
            () -> run_gvm(fmk, gvm_kg0, DELTA_T, TOL, TOL; slopes = :nodes, refine = false, kappa = :matched, ablate = :gamma),
            sane_gvm)
        if g !== nothing
            gvm_kg0 = g
            gvm_ok["GVM :nodes κ match Γ=0"] = gvm_kg0
        end
        gvm_s = round(time() - gvm_t0; digits = 2)

        # Sample every live method in Euclidean space (common random numbers).
        # Sampling failures are guarded: they mark the method dead instead of
        # killing the run.
        model_mats = Dict{String,Matrix{Float64}}()
        for j = 1:REPLICA_COUNT
            name = j == 1 ? "MC replica (noise floor)" : "MC replica #$j (noise floor)"
            model_mats[name] = reduce(hcat, truth_bs[j])
        end
        if ut_d !== nothing && !("UT (eucl)" in dead)
            m = safe_sample!(dead, step, "UT (eucl)", () -> sample_eucl(ut_d, NSAMPLES, method_rng(2, step)))
            m !== nothing && (model_mats["UT (eucl)"] = m)
        end
        if stm_d !== nothing && !("STM (eucl)" in dead)
            m = safe_sample!(dead, step, "STM (eucl)", () -> sample_eucl(stm_d, NSAMPLES, method_rng(3, step)))
            m !== nothing && (model_mats["STM (eucl)"] = m)
        end
        if utk_d !== nothing && !("UT (MEE->EUCL)" in dead)
            m = safe_sample!(dead, step, "UT (MEE->EUCL)", () -> sample_mee_to_eucl(utk_d, NSAMPLES, method_rng(4, step)))
            m !== nothing && (model_mats["UT (MEE->EUCL)"] = m)
        end
        if stmk_d !== nothing && !("STM (MEE->EUCL)" in dead)
            m = safe_sample!(dead, step, "STM (MEE->EUCL)", () -> sample_mee_to_eucl(stmk_d, NSAMPLES, method_rng(5, step)))
            m !== nothing && (model_mats["STM (MEE->EUCL)"] = m)
        end
        for (name, gvm) in gvm_ok
            i = findfirst(==(name), METHOD_NAMES)
            m = safe_sample!(dead, step, name, () -> sample_gvm_to_eucl(gvm, NSAMPLES, method_rng(i, step)))
            m !== nothing && (model_mats[name] = m)
        end

        compare_t0 = time()
        mat_truth_scaled = mat_truth ./ REF
        for (i, name) in enumerate(METHOD_NAMES)
            if name in dead
                continue
            end
            X = model_mats[name] ./ REF
            r = compare_samples(X, mat_truth_scaled; dirs = dirs, n_perm = NPERM, rng = method_rng(99, step))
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
        compare_s = round(time() - compare_t0; digits = 2)

        println(stderr, "[step $step/$nsteps] done: truth=$(truth_s)s analytic=$(analytic_s)s gvm=$(gvm_s)s compare=$(compare_s)s total=$(round(time() - step_t0; digits = 2))s t=$(elapsed_s())s")
        flush(stderr)

        # Persist after every step so an interrupted run keeps its results.
        if out_path != ""
            write_h5(out_path, metrics, case_i, cov_i)
        end

    end

    # ------------------------------ summary ------------------------------
    colnames = ["sw1", "mshift", "covrel", "skew", "kurt", "p_med", "p_bonf", "tv"]
    floor_idx = [i for (i, name) in enumerate(METHOD_NAMES) if startswith(name, "MC replica")]
    println("\n=== Time-averaged (live steps) | final-step metrics ===")
    println("(a method's time average covers only its LIVE steps; do not rank it against methods that survived all steps)")
    println(rpad("method", 26), join(rpad.(colnames, 15), ""))
    for (i, name) in enumerate(METHOD_NAMES)
        startswith(name, "MC replica") && continue
        # Average only the steps where the method was alive (a dead step is an
        # all-NaN row); report the step at which it died.
        death = findfirst(s -> all(isnan, view(metrics, i, :, s)), 1:nsteps)
        parts = map(1:8) do k
            vals = filter(isfinite, metrics[i, k, :])
            v_end = metrics[i, k, end]
            avg = isempty(vals) ? "dead" : string(round(mean(vals); sigdigits = 3))
            fin = isnan(v_end) ? "dead" : string(round(v_end; sigdigits = 3))
            rpad("$avg/$fin", 15)
        end
        tag = death === nothing ? "" : " [died @step $death/$nsteps]"
        println(rpad(name, 26), join(parts, ""), tag)
    end

    # Noise floor as a DISTRIBUTION: per-replica time-averaged metrics.
    # A single replica is one random draw of Monte-Carlo noise — methods can
    # legitimately score below it.
    for k = 1:8
        vals = [begin
            v = mean(filter(isfinite, metrics[i, k, :]))
            isfinite(v) ? v : nothing
        end for i in floor_idx]
        vv = filter(x -> x !== nothing, vals)
        isempty(vv) && continue
        lo, hi = extrema(vv)
        println(rpad("floor $(colnames[k]) (nrep=$(length(vv)))", 30),
            "min/mean/max = ", round(lo; sigdigits = 3), " / ",
            round(mean(vv); sigdigits = 3), " / ", round(hi; sigdigits = 3))
    end

    println("\n=== sw1 trajectory ===")
    for (i, name) in enumerate(METHOD_NAMES)
        traj = [isnan(metrics[i, 1, s]) ? "dead" : string(round(metrics[i, 1, s]; sigdigits = 3)) for s = 1:nsteps]
        println(rpad(name, 26), traj)
    end

    if out_path != ""
        write_h5(out_path, metrics, case_i, cov_i)
        println("saved to $out_path")
    end

    return metrics
end

# Only run when executed as a script, so probe scripts can include this file
# and reuse the case data / helpers without triggering a full comparison.
if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
