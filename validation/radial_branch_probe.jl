#=
Read-only diagnostics of radial boundary branch conventions.

Run from the repository root with `julia --project=. validation/radial_branch_probe.jl`.
This script does not change solver code or turn off any acceptance check. It
samples the low-frequency boundary representation itself, so angular mode
tracking and later ODE propagation cannot hide the source of a discontinuity.

Add `--query` for the separate pure-imaginary query-route audit. Its temporary
copy changes only the exact-axis infinity ray, and its independent comparison
normalizes the seed before Float64 Taylor continuation to prevent underflow.
`--seed-factor=1.05` repeats that comparison from a different valid seed and
writes a separate CSV without replacing the default factor-1.2 results.
=#
using JiangHan
using Printf
using LinearAlgebra

const JH = JiangHan
const AUDIT_OUTPUT = joinpath(@__DIR__, "..", "output", "imaginary_frequency")
mkpath(AUDIT_OUTPUT)

function csvline(io, fields)
    println(io, join(("\"" * replace(string(x), "\"" => "\"\"") * "\"" for x in fields), ","))
    flush(io)
end

if !("--query" in ARGS)
    open(joinpath(AUDIT_OUTPUT, "radial_audit_ray_geometry.csv"), "w") do io
        csvline(
            io,
            (
                "omega_re",
                "omega_im",
                "julia_x_re",
                "julia_x_im",
                "right_native_x_re",
                "right_native_x_im",
                "julia_outgoing_exp_real",
                "native_outgoing_exp_real",
            ),
        )
        for wi in (-0.1, 0.1), wr in (-1e-8, -0.0, 0.0, 1e-8)
            w = complex(wr, wi)
            angle = atan(wi, abs(wr))
            x_julia = -100.0 * exp(-im * sign(wr) * angle)
            x_native = -100.0 * exp(-im * (wr < 0 ? -1 : 1) * angle)
            # Leading physical outgoing wave is exp(-2i*omega*kappa*x).
            kappa = sqrt(1 - 0.7 ^ 2)
            sigma = -2im * w * kappa
            csvline(
                io,
                (
                    wr,
                    wi,
                    real(x_julia),
                    imag(x_julia),
                    real(x_native),
                    imag(x_native),
                    real(sigma * x_julia),
                    real(sigma * x_native),
                ),
            )
        end
    end

    open(joinpath(AUDIT_OUTPUT, "radial_audit_low_boundary.csv"), "w") do io
        csvline(io, ("case", "branch", "metric", "value_re", "value_im", "status"))
        # The first case exactly reproduces the parent's failing smoke-test lambda.
        cases = [
            (
                "smoke_positive_zero_1e-6",
                complex(0.0, -1e-6),
                complex(3.999999999999877, 4.666666666666647e-6),
            ),
            (
                "smoke_negative_zero_1e-6",
                complex(-0.0, -1e-6),
                complex(3.999999999999877, 4.666666666666647e-6),
            ),
            ("fixed_negative_1e-4", -1e-4im, 4.0 + 0im),
            ("fixed_positive_1e-4", 1e-4im, 4.0 + 0im),
        ]
        for (name, w, lambda) in cases
            p = TeukolskyMode(-2, 2, 2, 0.7, w; lambda)
            start = complex(-max(8., (p.l + 1) / (p.kappa * abs(w))))
            for branch in (:in, :out)
                record(metric, value; status = "ok") =
                    csvline(io, (name, branch, metric, real(value), imag(value), status))
                try
                    q = low_frequency_series(p, branch)
                    record("nu", q.mst.nu)
                    record("nu_equation_residual", q.mst.residual)
                    record("x_seed", start)
                    z = 2im * q.mode.epsilon * q.mode.kappa * (1 - start)
                    record("U_argument", branch == :out ? -z : z)
                    state_big = series_value(q, start)
                    state = Tuple(ComplexF64.(state_big))
                    record("seed_value", state[1])
                    record("seed_log_derivative", state[2] / state[1])
                    try
                        cr = JH.check_local_analyticity(
                            p,
                            t -> series_value(q, t),
                            start,
                            state,
                            min(abs(start), abs(1 - start)) / 2;
                            scalar = t -> JH.series_scalar(q, t),
                        )
                        record(
                            "CR_acceptance_ratio",
                            cr.acceptance_ratio;
                            status = cr.passed ? "passed" : "failed",
                        )
                        record("CR_step", cr.step)
                        record("CR_derivative_error", cr.derivative_error)
                    catch e
                        csvline(
                            io,
                            (name, branch, "CR_exception", "", "", sprint(showerror, e)),
                        )
                    end
                    # These symmetric off-axis values use the same omega and lambda.
                    # Compare both raw values and logarithmic derivatives, which
                    # remove arbitrary multiplicative normalization.
                    for fraction in (1e-4, 1e-6, 1e-8, 1e-10, 1e-12)
                        h = fraction * abs(start)
                        plus = series_value(q, start + im * h)
                        minus = series_value(q, start - im * h)
                        record("x_imag_offset_$(fraction)", h)
                        record(
                            "value_jump_$(fraction)",
                            (plus[1] - minus[1]) / max(abs(plus[1]), abs(minus[1])),
                        )
                        record(
                            "log_derivative_jump_$(fraction)",
                            plus[2] / plus[1] - minus[2] / minus[1],
                        )
                        record("center_to_plus_$(fraction)", state_big[1] / plus[1])
                        record("center_to_minus_$(fraction)", state_big[1] / minus[1])
                    end
                catch e
                    csvline(io, (name, branch, "exception", "", "", sprint(showerror, e)))
                end
                println("Boundary audit completed: ", name, " ", branch)
                flush(stdout)
            end
        end
    end

    open(joinpath(AUDIT_OUTPUT, "radial_audit_frobenius.csv"), "w") do io
        csvline(
            io,
            (
                "omega_im",
                "branch",
                "rho_out",
                "minimum_denominator",
                "denominator_order",
                "status",
            ),
        )
        # Schwarzschild makes the index difference rho_out=s+4i*omega real.
        # The exact quarter-integer points below exercise resonant recurrences.
        for wi in (-0.25, -0.5, -0.75, 0.25), branch in (:in, :out)
            p = TeukolskyMode(-2, 2, 2, 0., complex(0., wi); lambda = 4.)
            b, _ = JH.p_equation(p)
            rho = branch == :in ? 0im : 1 - b[1]
            denominators = [(n + rho) * (n + rho - 1 + b[1]) for n = 1:40]
            order = argmin(abs.(denominators))
            status = try
                horizon_series(p, branch; order = 40)
                "passed"
            catch e
                sprint(showerror, e)
            end
            csvline(io, (wi, branch, 1 - b[1], abs(denominators[order]), order, status))
        end
    end

    println("Radial branch audit saved under ", AUDIT_OUTPUT)
end

# Reproduce the parent's controlled ray-only experiment in a temporary module.
# No source file, numerical tolerance, acceptance test, or arithmetic is changed
# in the installed package. The extra probe compares the actual query route with
# inward continuation from a valid real infinity seed for the recessive Rup.
function right_ray_module(directory)
    source = normpath(joinpath(@__DIR__, "..", "src"))
    for name in readdir(source)
        endswith(name, ".jl") || continue
        content = read(joinpath(source, name), String)
        if name == "solver.jl"
            old = "sign(real(p.omega))"
            length(findall(old, content)) == 1 || error("infinity ray source changed")
            content =
                replace(content, old => "(iszero(real(p.omega)) ? 1 : sign(real(p.omega)))")
        end
        write(joinpath(directory, name), content)
    end
    container = Module(:RadialQueryAudit)
    Base.include(container, joinpath(directory, "JiangHan.jl"))
    getfield(container, :JiangHan)
end

latest(f, args...; kwargs...) = Base.invokelatest(f, args...; kwargs...)

function query_route_audit(io, implementation, magnitude, high_frequency; seed_factor = 1.2)
    omega = complex(0.0, magnitude)
    lambda = separation_constant(-2, 2, 2, 0.7 * omega)
    mode = latest(implementation.TeukolskyMode, -2, 2, 2, 0.7, omega; lambda)
    solution = latest(implementation.solve_radial, mode; high_frequency)
    local_basis = solution.infinity[2]
    for radius in (3.0, 5.0, 10.0)
        x = latest(implementation.xcoordinate, mode, radius)
        path = solution.paths[4]
        covered = findfirst(p -> abs(x - latest(implementation.center, p)) <= p.radius, path)
        anchor, state = solution.seeds[4]
        anchor_id = 0
        for (index, patch) in enumerate(path)
            c = latest(implementation.center, patch)
            if abs(c - x) < abs(anchor - x)
                anchor = c
                anchor_id = index
                state = latest(implementation.patch_value, mode, patch, anchor)
            end
        end
        route =
            -x >= local_basis.radius ? "direct_infinity" :
            covered === nothing ? "nearest_anchor_continuation" : "cached_patch"
        actual = latest(implementation.radial, solution, :up, radius)

        # All points start from a converged infinity series on the negative real
        # x axis. For positive Im(omega), Rup is recessive there and inward
        # propagation damps the unwanted growing mode relative to Rup.
        stable_seed = complex(-seed_factor * max(local_basis.radius, abs(x)))
        # The transformed P may be below Float64's range even when physical R
        # is representable. Evaluate this *same* Float64-coefficient seed with
        # a wide exponent range, remove one constant scale, then perform the
        # actual Taylor continuation in Float64. Restore the scale only after
        # converting to physical R. This is a diagnostic, not a solver patch.
        big_initial =
            latest(implementation.series_value, local_basis, Complex{BigFloat}(stable_seed))
        seed_scale = maximum(abs, big_initial)
        isfinite(seed_scale) && seed_scale > 0 || error("zero/nonfinite diagnostic seed")
        scaled_value(z) = Tuple(
            ComplexF64.(
                latest(implementation.series_value, local_basis, Complex{BigFloat}(z)) ./
                seed_scale,
            ),
        )
        scaled_scalar(z) = ComplexF64(
            latest(implementation.series_scalar, local_basis, Complex{BigFloat}(z)) /
            seed_scale,
        )
        stable_initial = scaled_value(stable_seed)
        boundary_cr = latest(
            implementation.check_local_analyticity,
            mode,
            scaled_value,
            stable_seed,
            stable_initial,
            min(abs(stable_seed), abs(1 - stable_seed)) / 2;
            tol = solution.cr_tolerance,
            scalar = scaled_scalar,
        )
        boundary_cr.passed || error("independent real infinity seed failed CR")
        stable_path, stable_end, _, stable_cr = latest(
            implementation.continue_path,
            mode,
            stable_seed,
            stable_initial,
            x;
            tol = max(solution.tolerance / 100, 10eps(Float64)),
            order = solution.order,
            high_frequency = false,
            cr_tol = solution.cr_tolerance,
        )
        stable_p =
            isempty(stable_path) ? stable_initial :
            latest(implementation.patch_value, mode, last(stable_path), complex(x))
        stable = Tuple(
            ComplexF64.(
                latest(
                    implementation.to_radial,
                    mode,
                    Complex{BigFloat}(x),
                    Tuple(Complex{BigFloat}.(stable_p) .* seed_scale),
                ),
            ),
        )
        all(isfinite, stable) && any(!iszero, stable) ||
            error("zero/nonfinite physical reference")
        relative = norm(collect(actual) - collect(stable)) / norm(collect(stable))
        anchor_r = 1 + mode.kappa - 2 * mode.kappa * anchor
        exp_amplification = exp(2 * magnitude * (radius - real(anchor_r)))
        residual = latest(implementation.radial_residual, solution, :up, radius)
        csvline(
            io,
            (
                magnitude,
                high_frequency,
                radius,
                x,
                local_basis.radius,
                route,
                something(covered, 0),
                anchor_id,
                real(anchor),
                imag(anchor),
                real(anchor_r),
                imag(anchor_r),
                exp_amplification,
                length(path),
                real(actual[1]),
                imag(actual[1]),
                real(actual[2]),
                imag(actual[2]),
                real(stable[1]),
                imag(stable[1]),
                real(stable[2]),
                imag(stable[2]),
                relative,
                abs(actual[1]) / abs(stable[1]),
                residual,
                solution.cr_max_acceptance_ratio,
                boundary_cr.acceptance_ratio,
                stable_cr.max_acceptance_ratio,
                real(stable_seed),
            ),
        )
    end
    println("Query audit completed: omega=", omega, ", WKB=", high_frequency)
    flush(stdout)
end

if "--query" in ARGS
    seed_option = findfirst(startswith("--seed-factor="), ARGS)
    seed_factor =
        seed_option === nothing ? 1.2 : parse(Float64, split(ARGS[seed_option], '=')[2])
    isfinite(seed_factor) && seed_factor > 1 || error("seed factor must exceed one")
    suffix = seed_option === nothing ? "" : "_seed$(seed_factor)"
    mktempdir() do temporary
        implementation = right_ray_module(temporary)
        open(joinpath(AUDIT_OUTPUT, "radial_audit_query_route$(suffix).csv"), "w") do io
            csvline(
                io,
                (
                    "omega_im",
                    "WKB",
                    "r",
                    "x",
                    "infinity_radius",
                    "query_route",
                    "covering_patch",
                    "nearest_anchor_patch",
                    "anchor_x_re",
                    "anchor_x_im",
                    "anchor_r_re",
                    "anchor_r_im",
                    "exponential_only_amplification",
                    "patch_count",
                    "actual_R_re",
                    "actual_R_im",
                    "actual_dR_re",
                    "actual_dR_im",
                    "inward_R_re",
                    "inward_R_im",
                    "inward_dR_re",
                    "inward_dR_im",
                    "state_relative_difference",
                    "R_magnitude_ratio",
                    "actual_ode_residual",
                    "construction_CR_ratio",
                    "inward_seed_CR_ratio",
                    "inward_path_CR_ratio",
                    "inward_seed_x",
                ),
            )
            for (magnitude, wkb) in ((5.0, true), (10.0, true), (30.0, true), (30.0, false))
                try
                    query_route_audit(io, implementation, magnitude, wkb; seed_factor)
                catch error
                    println(
                        stderr,
                        "Query audit failed for ",
                        (magnitude, wkb),
                        ": ",
                        sprint(showerror, error, catch_backtrace()),
                    )
                end
            end
        end
    end
end
