# Two same-input references for the opposite sides of the imaginary axis from
# the |Im(omega)| = 100 cases in lateral_interface_reference.jl.
using JiangHan
using LinearAlgebra

BLAS.set_num_threads(1)

const GREEN_CASES = ((1e-8, 100.0, 10.0), (-1e-8, -100.0, 3.0))
const OUTPUT_PATH =
    joinpath(@__DIR__, "..", "output", "lateral_repair", "interface_supplement.csv")

open(OUTPUT_PATH, "w") do io
    println(io, "omega_re,omega_im,kind,r,rprime,branch,component,re,im")
    for (omega_re, omega_im, radius) in GREEN_CASES
        omega = complex(omega_re, omega_im)
        # Float64 inputs select the guarded near-axis implementation. Its two
        # independent precision/tolerance calculations validate the complete
        # Green expression before rounding, including unrepresentable raw R's.
        solution = solve_radial(-2, 2, 2, 0.7, omega; lambda = 4)
        @assert solution isa JiangHan.GuardedRadialSolution
        value = green_function(solution, radius, radius)
        @assert isfinite(value)
        println(
            io,
            join(
                (
                    omega_re,
                    omega_im,
                    "green",
                    radius,
                    radius,
                    "none",
                    1,
                    real(value),
                    imag(value),
                ),
                ',',
            ),
        )
        flush(io)
        println(
            "omega = ",
            omega,
            ", r = ",
            radius,
            ", G = ",
            value,
            ", working precision = ",
            solution.working_precision,
        )
        flush(stdout)
    end
end
