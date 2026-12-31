# OrbitalUncertainty.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
module OrbitalUncertainty

using SatelliteToolbox
using ReferenceFrameRotations
using StaticArrays
using Statistics
using LinearAlgebra
using OrdinaryDiffEq
using Distributions
using Bessels
using Random
using NLLSsolver
using Static: static
using PDMats
using InvertedIndices
using Roots

# ForceModel
include("dynamics/ForceModel.jl")
include("dynamics/Utils.jl")
export ForceModel, J2Force, EGM96Force, SimpleDragForce
export acceleration, force_model, propagate_orbit
export kepler_to_euclid, kepler_to_array, euclid_to_kepler
export kepler_to_mee, mee_to_kepler
export euclid_to_mee, mee_to_euclid
export get_csn_basis, csn_acceleration_to_mee
export isapprox_angle

include("propagators/MonteCarlo.jl")
export run_monte_carlo

include("propagators/UT.jl")
export SigmaVectors, ut_propagate, run_ut, nearest_pd_matrix
export equilibrated_sqrt, equilibrated_pdm

include("propagators/STM.jl")
export run_stm

include("propagators/PolyChaos.jl")
export AbstractPCEBasis, AbstractPCEQuadrature
export nvars, multi_index, eval_basis, eval_basis!, nodes, weights, galerkin
export OprlBasis, OprlQuadrature
export hermite_basis

include("statistics/GVM.jl")
export GaussVonMises, decanonicalize, mahalanobis, canon_mahalanobis, moment_match, resultant_to_kappa
include("statistics/NLL.jl")
export nll, gaussian_nll, gaussian_nll_from_q, gvm_nll
include("propagators/GVM.jl")
export GVMSigmaVectors, b12, gvm_propagate, run_gvm

include("statistics/EnergyTest.jl")
export energy_metric,
    energy_metric_reference,
    withen_union,
    energy_test_null_distribution!,
    energy_test,
    distance_matrix,
    energy_metric_on_distance_matrix,
    center_distance_matrix!

include("statistics/SlicedDiagnostics.jl")
export slice_directions,
    project,
    wasserstein1,
    ks_statistic,
    sliced_wasserstein,
    slice_panel,
    ks_permutation_test,
    sliced_ks_test,
    rank_histogram,
    moment_diagnostics,
    compare_samples

# Utils 
EARTH_FM_NEWTON = ForceModel(GM_EARTH, (), Val(true))
EARTH_FM_KEPLER = ForceModel(GM_EARTH, (), Val(false))
export EARTH_FM_NEWTON, EARTH_FM_KEPLER

EARTH_FM_WITH_J2_TUPLE = (J2Force(EARTH_EQUATORIAL_RADIUS, EGM_1996_J2),)
EARTH_FM_WITH_J2_NEWTON = ForceModel(GM_EARTH, EARTH_FM_WITH_J2_TUPLE, Val(true))
EARTH_FM_WITH_J2_KEPLER = ForceModel(GM_EARTH, EARTH_FM_WITH_J2_TUPLE, Val(false))
export EARTH_FM_WITH_J2_TUPLE, EARTH_FM_WITH_J2_NEWTON, EARTH_FM_WITH_J2_KEPLER

# To fix LSP on tests
@static if false
    module TestScope
    include("../test/runtests.jl")
    end
end

# To fix LSP on figures (Change to the one you're working on!)
@static if false
    module FigureScope
    include("../figures/MahalanobisTestPlot.jl")
    end
end

end # module OrbitalUncertainty
