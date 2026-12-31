# Cases.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------

using OrbitalUncertainty
using LinearAlgebra
using SatelliteToolbox
using Distributions
using JSON
using Random
import CairoMakie

include("Utils.jl")

const CASES_JSON_PATH =
    normpath(joinpath(@__DIR__, "..", "..", "writeup", "cases.json"))
const CASES_DATA = JSON.parsefile(CASES_JSON_PATH)

const CASES_MU = Float64(CASES_DATA["constants"]["mu"])
const CASES_J2 = Float64(CASES_DATA["constants"]["j2"])

# The JSON copies must agree with the constants actually used by the
# propagators (GM_EARTH in ForceModel and EGM_1996_J2 in EARTH_FM_WITH_J2_TUPLE)
@assert CASES_MU == GM_EARTH "cases.json mu=$(CASES_MU) != GM_EARTH=$(GM_EARTH)"
@assert CASES_J2 == EGM_1996_J2 "cases.json j2=$(CASES_J2) != EGM_1996_J2=$(EGM_1996_J2)"

# Drag case: exponential atmosphere and lognormal ballistic coefficient
const CASES_DRAG_RHO0 = Float64(CASES_DATA["drag"]["rho0"])
const CASES_DRAG_R0 = Float64(CASES_DATA["drag"]["r0"])
const CASES_DRAG_H = Float64(CASES_DATA["drag"]["H"])
const CASES_DRAG_LOG_BETA_MEAN = Float64(CASES_DATA["drag"]["log_beta_mean"])
const CASES_DRAG_LOG_BETA_VAR = Float64(CASES_DATA["drag"]["log_beta_var"])

# Mean MEE elements [p, f, g, h, k, L] for each orbit case
const CASES_MEAN_MEE = [
    Float64.(orbit["mee"]) for orbit in CASES_DATA["orbits"]
]

# Covariance matrices in RTN coordinates, scaled by the radius and velocity of
# the starting point. JSON stores them row by row, matching the Typst tables.
const CASES_COV_RTN_SCALED = [
    permutedims(reduce(hcat, [Float64.(row) for row in covariance["matrix"]]))
    for covariance in CASES_DATA["covariances"]
]

function case_covariance(μ, Σ)
    # Returns both Σ and the rotation matrix from RTN->ECI
    rv = mee_to_euclid(μ..., CASES_MU)
    r = rv[1:3]
    v = rv[4:6]

    # RTN basis
    n = cross(r, v)
    t = cross(n, r)
    ru = r / norm(r)
    nu = n / norm(n)
    tu = t / norm(t)
    R_3x3 = hcat(ru, tu, nu)
    R = [R_3x3 zeros(3, 3); zeros(3, 3) R_3x3]

    # Scale matrix
    vorb = sqrt(CASES_MU / norm(r))
    S = Diagonal([norm(r), norm(r), norm(r), vorb, vorb, vorb])

    # Bring the uncertainty to ECI
    return Symmetric(R * S * Σ * S' * R'), R
end

function _parse_json_matrix(rows)
    return permutedims(reduce(hcat, [Float64.(row) for row in rows]))
end

# Serialize matrices row-major in JSON: JSON.print emits Julia matrices column
# by column as nested arrays, so transpose on the way out and back in.
_gvm_to_dict(g::GaussVonMises) = Dict(
    "mu" => collect(g.μ),
    "alpha" => g.α,
    "beta" => collect(g.β),
    "gamma" => permutedims(Matrix(g.Γ)),
    "kappa" => g.κ,
    "A" => permutedims(Matrix(g.A)),
)

function _parse_gvm(entry)
    μ = Float64.(entry["mu"])
    α = Float64(entry["alpha"])
    β = Float64.(entry["beta"])
    Γ = _parse_json_matrix(entry["gamma"])
    κ = Float64(entry["kappa"])
    A = _parse_json_matrix(entry["A"])
    return GaussVonMises(μ, α, β, Symmetric(Γ), κ; A = LowerTriangular(A))
end

const _INITIAL_MEE_DATA = get(CASES_DATA, "initial_mee", nothing)
const CASES_INITIAL_MEE_MEAN = _INITIAL_MEE_DATA === nothing ? nothing : [
    [Float64.(entry["mean"]) for entry in row] for
    row in _INITIAL_MEE_DATA["moments"]
]
const CASES_INITIAL_MEE_SEEDS = _INITIAL_MEE_DATA === nothing ? nothing : [
    [Int(entry["seed"]) for entry in row] for
    row in _INITIAL_MEE_DATA["moments"]
]
const CASES_INITIAL_MEE_COV = _INITIAL_MEE_DATA === nothing ? nothing : [
    [_parse_json_matrix(entry["covariance"]) for entry in row] for
    row in _INITIAL_MEE_DATA["moments"]
]
const CASES_INITIAL_GVM = _INITIAL_MEE_DATA === nothing ? nothing : [
    [
        haskey(entry, "gvm") ? _parse_gvm(entry["gvm"]) : nothing for
        entry in row
    ] for row in _INITIAL_MEE_DATA["moments"]
]

# Cached initial MEE Gaussian from Monte-Carlo moment matching of the
# Euclidean -> MEE pushforward. The raw covariance is clamped in scaled space
# so it is safe to build an MvNormal even when the MEE coordinates have very
# different units/scales.
function initial_mee_distribution(case_i::Integer, cov_i::Integer)
    CASES_INITIAL_MEE_MEAN === nothing && error(
        "cases.json has no initial_mee section; run regenerate_initial_mee!()",
    )
    μ = CASES_INITIAL_MEE_MEAN[case_i][cov_i]
    P = CASES_INITIAL_MEE_COV[case_i][cov_i]
    return MvNormal(μ, Matrix(equilibrated_pdm(P)))
end

# Precomputed initial GVM from moment_match(initial_mee_distribution(...), 6).
# For drag states, extend the Euclidean block with the independent log-beta
# coordinate inserted before the angular coordinate L.
function initial_gvm_distribution(case_i::Integer, cov_i::Integer; drag = false)
    CASES_INITIAL_GVM === nothing && error(
        "cases.json has no initial GVM data; run regenerate_initial_mee!()",
    )
    g = CASES_INITIAL_GVM[case_i][cov_i]
    g === nothing && error(
        "cases.json is missing GVM data; run regenerate_initial_mee!()",
    )
    drag || return g

    n = length(g.μ)
    A_ext = zeros(n + 1, n + 1)
    A_ext[1:n, 1:n] .= Matrix(g.A)
    A_ext[n + 1, n + 1] = sqrt(CASES_DRAG_LOG_BETA_VAR)
    Γ_ext = zeros(n + 1, n + 1)
    Γ_ext[1:n, 1:n] .= Matrix(g.Γ)
    μ_ext = vcat(collect(g.μ), CASES_DRAG_LOG_BETA_MEAN)
    β_ext = vcat(collect(g.β), 0.0)
    return GaussVonMises(
        μ_ext,
        g.α,
        β_ext,
        Symmetric(Γ_ext),
        g.κ;
        A = LowerTriangular(A_ext),
    )
end

const CASES_MC_SAMPLES = 10_000_000
const CASES_MC_SEED = 20261231
const CASES_MC_BATCH = 100_000

# Estimate mean and covariance of the Euclidean -> MEE pushforward by MC.
function simulate_initial_mee_moments(
    μ_mee,
    Σ_scaled;
    nsamples = CASES_MC_SAMPLES,
    seed = CASES_MC_SEED,
)
    Σ_eucl, _ = case_covariance(μ_mee, Σ_scaled)
    μ_eucl = mee_to_euclid(μ_mee..., CASES_MU)
    dist = MvNormal(μ_eucl, Symmetric(Matrix(Σ_eucl)))
    rng = MersenneTwister(seed)

    ref = Float64.(collect(μ_mee))
    n = Int(nsamples)
    batch = min(Int(CASES_MC_BATCH), n)
    sum_d = zeros(6)
    sum_dd = zeros(6, 6)
    D = zeros(6, batch)

    done = 0
    while done < n
        nb = min(batch, n - done)
        X = rand(rng, dist, nb)
        @inbounds for k = 1:nb
            y = euclid_to_mee(
                X[1, k],
                X[2, k],
                X[3, k],
                X[4, k],
                X[5, k],
                X[6, k],
                CASES_MU,
            )
            for r = 1:5
                D[r, k] = y[r] - ref[r]
            end
            D[6, k] = rem2pi(y[6] - ref[6], RoundNearest)
        end
        Db = view(D, :, 1:nb)
        sum_d .+= vec(sum(Db, dims = 2))
        sum_dd .+= Db * Db'
        done += nb
    end

    nf = Float64(n)
    dmean = sum_d / nf
    μ = ref .+ dmean
    P = (sum_dd - nf * (dmean * dmean')) / (nf - 1)
    return μ, Matrix(Symmetric((P + P') / 2))
end

function regenerate_initial_mee!(
    path = CASES_JSON_PATH;
    nsamples = CASES_MC_SAMPLES,
    seed = CASES_MC_SEED,
)
    data = JSON.parsefile(path)
    ncases = length(CASES_MEAN_MEE)
    nmats = length(CASES_COV_RTN_SCALED)
    results = Vector{Tuple{Vector{Float64},Matrix{Float64}}}(undef, ncases * nmats)
    Threads.@threads for idx = 1:(ncases * nmats)
        case_i = div(idx - 1, nmats) + 1
        cov_i = mod(idx - 1, nmats) + 1
        results[idx] = simulate_initial_mee_moments(
            CASES_MEAN_MEE[case_i],
            CASES_COV_RTN_SCALED[cov_i];
            nsamples = nsamples,
            seed = seed + idx,
        )
    end
    moments = [
        [
            begin
                idx = (case_i - 1) * nmats + cov_i
                μ, P = results[idx]
                dist = MvNormal(μ, Matrix(equilibrated_pdm(P)))
                g = moment_match(dist, 6)
                Dict(
                    "seed" => seed + idx,
                    "mean" => μ,
                    "covariance" => P,
                    "gvm" => _gvm_to_dict(g),
                )
            end for cov_i = 1:nmats
        ] for case_i = 1:ncases
    ]
    data["initial_mee"] = Dict(
        "method" => "MC moment matching of Euclidean -> MEE pushforward",
        "samples" => Int(nsamples),
        "seed" => Int(seed),
        "moments" => moments,
    )
    open(path, "w") do io
        JSON.print(io, data, 2)
        println(io)
    end
    return data["initial_mee"]
end

function main()
    CairoMakie.activate!(type = "pdf")
    ncases = length(CASES_MEAN_MEE)
    nmats = length(CASES_COV_RTN_SCALED)

    fig = Figure(size = (1900, 2050), figure_padding = 30)

    Legend(
        fig[0, 1:nmats],
        [LineElement(color = :black, linewidth = 3), LineElement(color = :red, linewidth = 3)],
        ["Original", "Tras 10 min"];
        orientation = :horizontal,
        labelsize = 36,
        framevisible = false,
        patchsize = (45, 20),
        colgap = 40,
    )

    for case_i = 1:ncases
        case_name = CASES_DATA["orbits"][case_i]["name"]
        row = 2 * case_i - 1
        for mat_i = 1:nmats
            ax3 = Axis3(
                fig[row, mat_i],
                title = "$case_name, matriz $mat_i",
                xlabel = "x [km]",
                ylabel = "y [km]",
                zlabel = "z [km]",
                aspect = :data,
                xgridcolor = :gray,
                ygridcolor = :gray,
                zgridcolor = :gray,
                titlesize = 34,
                xlabelsize = 28,
                ylabelsize = 28,
                zlabelsize = 28,
                xticklabelsize = 23,
                yticklabelsize = 23,
                zticklabelsize = 23,
            )

            μ = CASES_MEAN_MEE[case_i]
            Σ, R_eci2rtn = case_covariance(μ, CASES_COV_RTN_SCALED[mat_i])

            plot_ellipsoid_and_displaced!(
                ax3,
                Σ,
                R_eci2rtn,
                dt = 600;
                fontsize = 30,
                showlegend = false,
            )
        end
    end
    for row in (2, 4)
        rowsize!(fig.layout, row, 15)
    end

    save("../../writeup/img/orbitaluncertainty/cases.pdf", fig)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
