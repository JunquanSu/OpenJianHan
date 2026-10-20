module JiangHan

using LinearAlgebra
import GenericLinearAlgebra
import Arblib
using DoubleFloats: Double64

export TeukolskyMode, AngularMode, RadialSolution, solve_radial, angular_mode,
       separation_constant, spheroidal, spherical, angular_derivatives,
       radial, radial_derivatives, radial_residual, angular_residual,
       amplitudes, wronskian, wronskian_deviation, wronskian_condition, connection_coefficients,
       horizon_radii, tortoise, xcoordinate, rcoordinate, potential,
       horizon_series, infinity_series, ordinary_series, series_value,
       normal_potential, turning_points, wkb_local, wkb_horizon,
       mst_coefficients, low_frequency_series, green_function,
       boundary_determinant, find_mode, cauchy_riemann_check, analyticity_report, ConvergenceError

include("series.jl")
include("analyticity.jl")
include("angular.jl")
include("radial_series.jl")
include("high_frequency.jl")
include("low_frequency.jl")
include("solver.jl")
include("diagnostics.jl")
end
