# Cases.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------

using OrbitalUncertainty
using LinearAlgebra
using SatelliteToolbox
using Distributions
using JSON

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

function main()
    CairoMakie.activate!(type = "pdf")
    # CairoMakie.activate!(type = "png")
    # GLMakie.activate!()
    for case_i = 1:length(CASES_MEAN_MEE)
        case_name = CASES_DATA["orbits"][case_i]["name"]
        for mat_i = 1:length(CASES_COV_RTN_SCALED)
            fig = Figure(size = (600, 600))
            ax3 = Axis3(
                fig[1, 1],
                title = "Caso $case_name, matriz $mat_i",
                xlabel = "x [km]",
                ylabel = "y [km]",
                zlabel = "z [km]",
                aspect = :data,
                xgridcolor = :gray,
                ygridcolor = :gray,
                zgridcolor = :gray,
            )


            μ = CASES_MEAN_MEE[case_i]
            Σ, R_eci2rtn = case_covariance(μ, CASES_COV_RTN_SCALED[mat_i])

            plot_ellipsoid_and_displaced!(ax3, Σ, R_eci2rtn, dt = 600)

            save("../../writeup/img/orbitaluncertainty/case_$(case_i)_$(mat_i).pdf", fig)
            # save("../../writeup/img/orbitaluncertainty/case_$(case_i)_$(mat_i).png", fig)
            # display(fig)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    include("Utils.jl")
    main()
end
