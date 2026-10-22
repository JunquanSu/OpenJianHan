# Regression sweep of the two imaginary-frequency banks (never Re(omega)=0).
# Run `julia --project=. validation/lateral_repair.jl [--quick] [--large]`.
# Raw states, timings, CR metadata, and explicit range failures are retained.
using JiangHan, LinearAlgebra

BLAS.set_num_threads(1)

const J = JiangHan
const DIRECTORY = "output/lateral_repair"
mkpath(DIRECTORY)
quick = "--quick" in ARGS
large = "--large" in ARGS
magnitudes =
    large ? (100.0,) :
    quick ? (0.001, 0.1, 10.0, 30.0) : (0.0001, 0.001, 0.1, 1.0, 5.0, 10.0, 30.0)
epsilons = quick || large ? (1e-8,) : (1e-3, 1e-6, 1e-8)
suffix = large ? "large" : quick ? "quick" : "sweep"
metadata = open(joinpath(DIRECTORY, "julia_$(suffix)_metadata.csv"), "w")
println(
    metadata,
    "omega_re,omega_im,lambda_source,lambda_re,lambda_im,kind,name,re,im,status,error",
)
atexit(() -> close(metadata))

# Avoid folding first-use compilation into the reported construction times.
solve_radial(-2, 2, 2, 0.7, 1e-6 - 0.1im; lambda = 4)
open(joinpath(DIRECTORY, "julia_$suffix.csv"), "w") do io
    println(
        io,
        "omega_re,omega_im,lambda_source,lambda_re,lambda_im,r,branch,component,re,im,construction_seconds,query_seconds,working_bits,cr_ratio,status,error",
    )
    for sigma in magnitudes,
        sign_im in (-1, 1),
        epsilon in epsilons,
        sign_re in (-1, 1),
        source in (:fixed, :angular)

        omega = complex(sign_re * epsilon, sign_im * sigma)
        lambda = source == :fixed ? 4.0 + 0im : separation_constant(-2, 2, 2, 0.7omega)
        prefix = (real(omega), imag(omega), source, real(lambda), imag(lambda))
        try
            elapsed = @elapsed sol = solve_radial(-2, 2, 2, 0.7, omega; lambda)
            report = analyticity_report(sol)
            bits = sol isa GuardedRadialSolution ? sol.working_precision : 53
            # Amplitudes must independently converge as well as radial states.
            try
                for (kind, payload) in
                    ((:amplitude, amplitudes(sol)), (:connection, connection_coefficients(sol)))
                    for (name, value) in pairs(payload)
                        println(
                            metadata,
                            join(
                                (prefix..., kind, name, real(value), imag(value), "ok", ""),
                                ',',
                            ),
                        )
                    end
                end
            catch exception
                message = replace(sprint(showerror, exception), ',' => ';', '\n' => ' ')
                println(
                    metadata,
                    join((prefix..., "metadata", "error", NaN, NaN, "error", message), ','),
                )
            end
            flush(metadata)
            for radius in (3.0, 5.0, 10.0), branch in (:in, :up)
                try
                    query_time = @elapsed state = radial(sol, branch, radius)
                    all(isfinite, state) && maximum(abs, state) > 0 ||
                        error("nonfinite or zero state")
                    residual = radial_residual(sol, branch, radius)
                    residual < 1e-10 || error("physical ODE residual $residual")
                    for j = 1:3
                        println(
                            io,
                            join(
                                (
                                    prefix...,
                                    radius,
                                    branch,
                                    j,
                                    real(state[j]),
                                    imag(state[j]),
                                    elapsed,
                                    query_time,
                                    bits,
                                    Float64(report.max_acceptance_ratio),
                                    "ok",
                                    "",
                                ),
                                ',',
                            ),
                        )
                    end
                catch exception
                    message = replace(sprint(showerror, exception), ',' => ';', '\n' => ' ')
                    println(
                        io,
                        join(
                            (
                                prefix...,
                                radius,
                                branch,
                                0,
                                NaN,
                                NaN,
                                elapsed,
                                NaN,
                                bits,
                                Float64(report.max_acceptance_ratio),
                                "query_error",
                                message,
                            ),
                            ',',
                        ),
                    )
                end
                flush(io)
            end
            # Batch/scalar agreement and output layout are part of the API contract.
            if !large
                out = Matrix{ComplexF64}(undef, 6, 3)
                radial!(out, sol, [3.0, 5.0, 10.0])
                for (column, radius) in enumerate((3.0, 5.0, 10.0)),
                    (index, branch) in enumerate((:in, :up))

                    expected = radial(sol, branch, radius)
                    out[(3index - 2):(3index), column] == collect(expected) ||
                        error("batch/scalar disagreement")
                end
            end
        catch exception
            message = replace(sprint(showerror, exception), ',' => ';', '\n' => ' ')
            println(
                io,
                join(
                    (
                        prefix...,
                        NaN,
                        "construction",
                        0,
                        NaN,
                        NaN,
                        NaN,
                        NaN,
                        0,
                        NaN,
                        "construction_error",
                        message,
                    ),
                    ',',
                ),
            )
            flush(io)
        end
    end
end
