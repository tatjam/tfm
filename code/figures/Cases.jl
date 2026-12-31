# Cases.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------

using OrbitalUncertainty
using LinearAlgebra
using SatelliteToolbox
using Distributions
using JSON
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
