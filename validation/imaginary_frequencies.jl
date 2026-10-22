# One isolated Julia diagnostic case. The Python runner supplies a process timeout
# and retains this flushed key/value record even if a later stage cannot finish.
using JiangHan
using LinearAlgebra

function record(io, key, value)
    escaped = replace(string(value), '"' => "\"\"")
    println(io, key, ",\"", escaped, '"')
    flush(io)
end

function diagnose(arguments)
    length(arguments) == 7 ||
        error("usage: imaginary_frequencies.jl re im method bits order lambda_mode output.csv")
    re, imaginary = parse.(Float64, arguments[1:2])
    method = Symbol(arguments[3])
    bits, order = parse.(Int, arguments[4:5])
    fixed_lambda = arguments[6] == "fixed"
    bits > 0 && setprecision(BigFloat, bits)
    T = bits == 0 ? Float64 : BigFloat
    a = T(0.7)
    omega = Complex{T}(complex(re, imaginary))
    mkpath(dirname(abspath(arguments[7])))
    open(arguments[7], "w") do io
        println(io, "key,value")
        record(io, "omega_re", re)
        record(io, "omega_im", imaginary)
        record(io, "bits", bits == 0 ? 53 : bits)
        record(io, "order", order)
        record(io, "requested_method", method)
        record(io, "lambda_mode", fixed_lambda ? "fixed_4" : "angular")
        stage = "angular"
        try
            record(io, "stage", stage)
            angular = nothing
            angular_tolerance = bits == 0 ? nothing : T(1e-38)
            elapsed =
                @elapsed angular = angular_mode(-2, 2, 2, a * omega; tol = angular_tolerance)
            record(io, "angular_seconds", elapsed)
            record(io, "angular_A_re", real(angular.A))
            record(io, "angular_A_im", imag(angular.A))
            record(io, "angular_error", angular.error)
            record(
                io,
                "angular_residual",
                maximum(angular_residual(angular, T(x)) for x in (-0.7, 0.23, 0.8)),
            )
            separation = fixed_lambda ? T(4) : angular.lambda
            record(io, "lambda_re", real(separation))
            record(io, "lambda_im", imag(separation))
            mode = TeukolskyMode(-2, 2, 2, a, omega; lambda = separation)
            stage = "radial_construction"
            record(io, "stage", stage)
            solution = nothing
            tolerance = bits == 0 ? T(1e-13) : T(1e-28)
            elapsed = @elapsed solution = solve_radial(
                mode;
                infinity = method,
                tol = tolerance,
                order,
                high_frequency = bits == 0,
                max_steps = 20000,
                low_frequency_bits = max(192, bits),
            )
            record(io, "radial_seconds", elapsed)
            record(io, "infinity_method", solution.infinity_method)
            record(io, "wkb_patches", solution.wkb_patches)
            record(io, "patches", sum(length, solution.paths))
            for j = 1:4
                record(io, "seed_$(j)_re", real(solution.seeds[j][1]))
                record(io, "seed_$(j)_im", imag(solution.seeds[j][1]))
            end
            report = analyticity_report(solution)
            record(io, "cr_checks", report.checks)
            record(io, "cr_max_acceptance_ratio", report.max_acceptance_ratio)
            stage = "radial_evaluation"
            record(io, "stage", stage)
            residual = zero(T)
            resolved_wronskian = zero(T)
            all_finite = true
            for r in T.((3.0, 5.0, 10.0))
                values = (radial(solution, :in, r)..., radial(solution, :up, r)...)
                all_finite &= all(isfinite, values)
                for (j, value) in enumerate(values)
                    record(io, "state_$(Int(r))_$(j)_re", real(value))
                    record(io, "state_$(Int(r))_$(j)_im", imag(value))
                end
                residual = max(
                    residual,
                    radial_residual(solution, :in, r),
                    radial_residual(solution, :up, r),
                )
                condition = wronskian_condition(solution, r)
                deviation = wronskian_deviation(solution, r)
                record(io, "wronskian_condition_$(Int(r))", condition)
                record(io, "wronskian_deviation_$(Int(r))", deviation)
                condition < T(1e4) && (resolved_wronskian = max(resolved_wronskian, deviation))
            end
            record(io, "finite", all_finite)
            record(io, "max_ode_residual", residual)
            record(io, "max_resolved_wronskian", resolved_wronskian)
            record(
                io,
                "status",
                all_finite && residual < T(1e-8) ? "returned_checks_pass" :
                "returned_checks_fail",
            )
        catch error
            record(io, "status", "exception")
            record(io, "failed_stage", stage)
            record(io, "error", sprint(showerror, error))
            trace = stacktrace(catch_backtrace())
            record(io, "trace", join(string.(trace[1:min(length(trace), 6)]), " | "))
        end
    end
end

diagnose(ARGS)
