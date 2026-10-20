# Inspect one mode before running a parameter sweep or a performance benchmark.
using JiangHan

"""
    inspect_mode(; a=0.7, omega=0.5, radii=(2.0, 10.0, 200.0), kwargs...)

Print the construction path and independent diagnostics for one physical mode.
Edit the keyword arguments below, or include this file in a Julia debugging
session and call `inspect_mode` directly. All radii must exceed the horizon.
"""
function inspect_mode(;
    s = -2,
    l = 2,
    m = 2,
    a = 0.7,
    omega = 0.5,
    radii = (2.0, 10.0, 200.0),
    solver_options...,
)
    # Construct the angular mode first so a failure can be isolated from radial
    # initialization. Supplying lambda to TeukolskyMode skips that angular work.
    mode = TeukolskyMode(s, l, m, a, omega)
    @show mode.lambda mode.kappa horizon_radii(mode)

    solution = solve_radial(mode; solver_options...)
    @show solution.infinity_method solution.match solution.tolerance solution.order
    @show analyticity_report(solution)

    # Internal path/seed order is horizon-in, horizon-out, infinity-in,
    # infinity-out. This read-only inspection is for debugging, not a stable API.
    basis_names = (:horizon_in, :horizon_out, :infinity_in, :infinity_out)
    for (name, path, seed) in zip(basis_names, solution.paths, solution.seeds)
        println(name, ": seed x = ", seed[1], ", cached patches = ", length(path))
    end

    for radius in radii
        println("\nr = ", radius, ", x = ", xcoordinate(mode, radius))
        for branch in (:in, :up)
            state = radial(solution, branch, radius; normalization = :unit)
            residual = radial_residual(solution, branch, radius)
            println(branch, ": (R, dR/dr, d²R/dr²) = ", state)
            println("  relative ODE residual = ", residual)
        end
        println("Wronskian deviation = ", wronskian_deviation(solution, radius))
        println("Wronskian cancellation estimate = ", wronskian_condition(solution, radius))
    end

    println("\nUnit-transmission amplitudes: ", amplitudes(solution; normalization = :unit))
    return solution
end

if abspath(PROGRAM_FILE) == @__FILE__
    inspect_mode()
end
