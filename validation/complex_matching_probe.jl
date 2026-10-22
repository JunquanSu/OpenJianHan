# Independent diagnostic only; does not change production matching or states.
# Julia --project=. validation/complex_matching_probe.jl [--positive] [--negative-real]
#   [--quick] [--infinity-order=512]
# Direct Frobenius germs are evaluated inside their checked radius. Infinity
# bases travel directly from their boundary seeds to each complex match.
using JiangHan, LinearAlgebra

BLAS.set_num_threads(1)
const JH = JiangHan
const OUTPUT = joinpath(@__DIR__, "..", "output", "lateral_repair")
mkpath(OUTPUT)

const SIGN_IM = "--positive" in ARGS ? 1 : -1
const SIGN_RE = "--negative-real" in ARGS ? -1 : 1
const INFINITY_ORDER = let option = findfirst(startswith("--infinity-order="), ARGS)
    isnothing(option) ? 180 : parse(Int, split(ARGS[option], '='; limit = 2)[2])
end
const SETTINGS =
    SIGN_IM > 0 ? ((1024, 112), (1280, 120)) :
    "--quick" in ARGS ? ((512, 112), (768, 120)) : ((512, 112), (768, 120), (896, 128))
const MATCHES =
    SIGN_IM > 0 ? ((-0.5, 0.0), (-0.45, -0.45), (0.4, -0.4)) :
    ((-0.5, 0.0), (-0.45, -0.45), (-0.45, 0.45), (0.3, -0.45), (0.4, -0.4), (0.5, -0.3))
const NAMES = (:infinity_in, :infinity_out, :horizon_in, :horizon_out)

function probe_horizon(mode, branch; tol)
    try
        return JH.lateral_horizon_series(mode, branch; tol)
    catch exception
        exception isa ConvergenceError || rethrow()
    end
    # For this unusually strict reference, production's final 4096-term
    # expansion can be accurate while the preceding 2048-term expansion is
    # not. Require one additional agreement test; do not relax its tolerance.
    radius = BigFloat(0.7)
    previous = horizon_series(mode, branch; order = 4096, tol)
    candidate = horizon_series(mode, branch; order = 8192, tol)
    state = series_value(candidate, complex(-radius))
    old_state = series_value(previous, complex(-radius))
    JH.lateral_component_agreement(state, old_state, tol) ||
        throw(ConvergenceError("8192-term diagnostic horizon reference did not converge"))
    tails = zeros(BigFloat, 3)
    for n = 8177:8192
        term = abs(candidate.coefficients[n + 1]) * radius ^ n
        tails[1] += term
        tails[2] += n * term / radius
        tails[3] += n * (n - 1) * term / radius ^ 2
    end
    rho, sigma = candidate.exponent, candidate.exponential
    factor = abs(exp(rho * log(radius) - sigma * radius))
    first = sigma - rho / radius
    second = -rho / radius ^ 2
    bounds =
        factor .* (
            tails[1],
            tails[2] + abs(first) * tails[1],
            tails[3] + 2abs(first) * tails[2] + abs(first ^ 2 + second) * tails[1],
        )
    relative_tail = maximum(zip(bounds, state)) do (bound, value)
        iszero(value) ? (iszero(bound) ? zero(BigFloat) : BigFloat(Inf)) : bound / abs(value)
    end
    relative_tail <= tol ||
        throw(ConvergenceError("8192-term diagnostic horizon tail exceeds tolerance"))
    JH.LocalSeries{BigFloat}(
        :horizon,
        candidate.coefficients,
        rho,
        sigma,
        radius,
        relative_tail,
    )
end

function checked_boundary(mode, basis, point, cr_tolerance)
    state = JH.series_value(basis, point)
    check = JH.check_local_analyticity(
        mode,
        z -> JH.series_value(basis, z),
        point,
        state,
        JH.boundary_neighborhood(basis, point);
        tol = cr_tolerance,
        scalar = z -> JH.series_scalar(basis, z),
    )
    check.passed || throw(ConvergenceError("diagnostic boundary failed CR at $point"))
    state, check.acceptance_ratio
end

function direct_infinity(mode, basis, seed, initial, point, tolerance, cr_tolerance)
    path, _, _, checks = JH.continue_path(
        mode,
        seed,
        initial,
        point;
        tol = tolerance,
        order = 132,
        high_frequency = false,
        cr_tol = cr_tolerance,
    )
    state = isempty(path) ? initial : JH.patch_value(mode, last(path), point)
    state, length(path), checks.max_acceptance_ratio
end

function determinant_and_condition(a, b)
    first = a[1] * b[2]
    second = a[2] * b[1]
    determinant = first - second
    condition =
        iszero(determinant) ? BigFloat(Inf) : (abs(first) + abs(second)) / abs(determinant)
    determinant, condition
end

function matching_values(mode, hin, hout, iin, iout, point)
    factor = JH.iota(mode, point)
    horizon_constant = -(mode.s + im * (mode.epsilon + mode.tau))
    infinity_constant = -2im * mode.epsilon * mode.kappa
    pairs = ((hin, iout), (hin, iin), (iout, hout), (iout, hin))
    multipliers = (
        factor / infinity_constant,
        -factor / infinity_constant,
        factor / horizon_constant,
        -factor / horizon_constant,
    )
    determinants = map(pair -> determinant_and_condition(pair...), pairs)
    coefficients = ntuple(j -> determinants[j][1] * multipliers[j], 4)
    conditions = ntuple(j -> determinants[j][2], 4)
    coefficients, conditions
end

function relative_error(a, b)
    denominator = max(abs(a), abs(b))
    iszero(denominator) ? zero(denominator) : abs(a - b) / denominator
end

function run_probe()
    previous = Dict{Tuple{Float64, Float64}, NTuple{4, Complex{BigFloat}}}()
    imaginary_label = SIGN_IM > 0 ? "positive" : "negative"
    real_label = SIGN_RE > 0 ? "" : "negative_real_"
    order_label = INFINITY_ORDER == 180 ? "" : "_order$(INFINITY_ORDER)"
    filename = "complex_matching_$(real_label)$(imaginary_label)$(order_label).csv"
    open(joinpath(OUTPUT, filename), "w") do io
        println(
            io,
            "bits,tolerance_digits,omega_re,omega_im,match_re,match_im,coefficient,value_re,value_im,determinant_condition,previous_setting_relative_difference,real_match_relative_difference,horizon_in_order,horizon_out_order,infinity_in_order,infinity_out_order,continuation_patches,cr_max_acceptance_ratio,seconds,status,error",
        )
        for (bits, digits) in SETTINGS
            try
                setprecision(BigFloat, bits) do
                    tolerance = BigFloat(10) ^ (-digits - 2)
                    cr_tolerance = BigFloat(500eps(Float64) ^ (4 / 5))
                    mode = TeukolskyMode(
                        -2,
                        2,
                        2,
                        BigFloat(0.7),
                        complex(BigFloat(SIGN_RE * 1e-8), BigFloat(SIGN_IM * 100));
                        lambda = 4,
                    )
                    horizons = (
                        probe_horizon(mode, :in; tol = tolerance),
                        probe_horizon(mode, :out; tol = tolerance),
                    )
                    infinities = (
                        infinity_series(mode, :in; tol = tolerance, max_order = INFINITY_ORDER),
                        infinity_series(
                            mode,
                            :out;
                            tol = tolerance,
                            max_order = INFINITY_ORDER,
                        ),
                    )
                    seeds = (
                        JH.balanced_infinity_seed(mode, infinities[1].radius),
                        # Preserve the unique decaying real-axis outgoing germ in
                        # the upper frequency half-plane, as production does.
                        SIGN_IM > 0 ? complex(-infinities[2].radius) :
                        JH.balanced_infinity_seed(mode, infinities[2].radius),
                    )
                    initials = map(zip(infinities, seeds)) do (basis, seed)
                        checked_boundary(mode, basis, seed, cr_tolerance)
                    end
                    real_reference = nothing
                    for point_key in MATCHES
                        # Mirror the candidate contour with the balanced seed's
                        # bank. A straight path must not cross the x>0 log cut.
                        point = complex(
                            BigFloat(point_key[1]),
                            BigFloat(-SIGN_RE * SIGN_IM * point_key[2]),
                        )
                        try
                            all(abs(point) < basis.radius for basis in horizons) || error(
                                "diagnostic match must lie within both checked horizon discs",
                            )
                            started = time_ns()
                            hin, cr1 = checked_boundary(mode, horizons[1], point, cr_tolerance)
                            hout, cr2 = checked_boundary(mode, horizons[2], point, cr_tolerance)
                            iin, count1, cr3 = direct_infinity(
                                mode,
                                infinities[1],
                                seeds[1],
                                initials[1][1],
                                point,
                                tolerance,
                                cr_tolerance,
                            )
                            iout, count2, cr4 = direct_infinity(
                                mode,
                                infinities[2],
                                seeds[2],
                                initials[2][1],
                                point,
                                tolerance,
                                cr_tolerance,
                            )
                            coefficients, conditions =
                                matching_values(mode, hin, hout, iin, iout, point)
                            seconds = (time_ns() - started) / 1e9
                            isnothing(real_reference) && (real_reference = coefficients)
                            changes =
                                haskey(previous, point_key) ?
                                ntuple(
                                    j ->
                                        relative_error(coefficients[j], previous[point_key][j]),
                                    4,
                                ) : ntuple(_ -> BigFloat(NaN), 4)
                            match_changes = ntuple(
                                j -> relative_error(coefficients[j], real_reference[j]),
                                4,
                            )
                            max_cr = max(cr1, cr2, cr3, cr4, initials[1][2], initials[2][2])
                            orders = map(
                                basis -> length(basis.coefficients) - 1,
                                (horizons..., infinities...),
                            )
                            for j = 1:4
                                row = (
                                    bits,
                                    digits,
                                    real(mode.omega),
                                    imag(mode.omega),
                                    real(point),
                                    imag(point),
                                    NAMES[j],
                                    real(coefficients[j]),
                                    imag(coefficients[j]),
                                    conditions[j],
                                    changes[j],
                                    match_changes[j],
                                    orders...,
                                    count1 + count2,
                                    max_cr,
                                    seconds,
                                    "ok",
                                    "",
                                )
                                println(io, join(row, ','))
                            end
                            previous[point_key] = coefficients
                            println(
                                "bits=$bits point=$point seconds=$seconds max_change=$(maximum(changes)) conditions=$(Float64.(conditions))",
                            )
                        catch exception
                            message =
                                replace(sprint(showerror, exception), ',' => ';', '\n' => ' ')
                            row = (
                                bits,
                                digits,
                                real(mode.omega),
                                imag(mode.omega),
                                real(point),
                                imag(point),
                                "error",
                                NaN,
                                NaN,
                                NaN,
                                NaN,
                                NaN,
                                0,
                                0,
                                0,
                                0,
                                0,
                                NaN,
                                NaN,
                                "error",
                                message,
                            )
                            println(io, join(row, ','))
                            println("bits=$bits point=$point error=$message")
                        end
                        flush(io)
                        flush(stdout)
                    end
                end
            catch exception
                exception isa InterruptException && rethrow()
                message = replace(sprint(showerror, exception), ',' => ';', '\n' => ' ')
                println(
                    io,
                    join(
                        (
                            bits,
                            digits,
                            SIGN_RE * 1e-8,
                            SIGN_IM * 100,
                            NaN,
                            NaN,
                            "construction",
                            NaN,
                            NaN,
                            NaN,
                            NaN,
                            NaN,
                            0,
                            0,
                            0,
                            0,
                            0,
                            NaN,
                            NaN,
                            "error",
                            message,
                        ),
                        ',',
                    ),
                )
                flush(io)
                println("bits=$bits construction_error=$message")
            end
        end
    end
end

run_probe()
