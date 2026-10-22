"""
Kerr angular and radial Teukolsky solutions in units `G = c = M = 1`.

Construct a `TeukolskyMode`, call `solve_radial`, and reuse the resulting
`RadialSolution` for radial values, derivatives, amplitudes, and diagnostics.
Every accepted continuation patch must pass an independent Cauchy–Riemann check.
"""
module JiangHan

using LinearAlgebra
import GenericLinearAlgebra
import Arblib
using DoubleFloats: Double64

export TeukolskyMode,
    AngularMode,
    RadialSolution,
    GuardedRadialSolution,
    solve_radial,
    angular_mode,
    separation_constant,
    spheroidal,
    spherical,
    angular_derivatives,
    radial,
    radial!,
    radial_derivatives,
    radial_residual,
    angular_residual,
    amplitudes,
    wronskian,
    wronskian_deviation,
    wronskian_condition,
    connection_coefficients,
    horizon_radii,
    tortoise,
    xcoordinate,
    rcoordinate,
    potential,
    horizon_series,
    infinity_series,
    ordinary_series,
    series_value,
    normal_potential,
    turning_points,
    wkb_local,
    wkb_horizon,
    mst_coefficients,
    low_frequency_series,
    green_function,
    boundary_determinant,
    find_mode,
    cauchy_riemann_check,
    analyticity_report,
    ConvergenceError

# Include order follows the numerical pipeline: polynomial arithmetic and CR
# checks support the angular mode and radial boundary expansions; continuation
# and matching then build the reusable solution inspected by diagnostics.
include("series.jl")
include("analyticity.jl")
include("angular.jl")
include("radial_series.jl")
include("high_frequency.jl")
include("low_frequency.jl")
include("solver.jl")
include("lateral.jl")
include("diagnostics.jl")
end
