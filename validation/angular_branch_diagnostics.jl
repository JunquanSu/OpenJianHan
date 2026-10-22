#!/usr/bin/env julia
# Run from the repository root with `julia --project=. validation/angular_branch_diagnostics.jl`.
# This diagnostic deliberately owns its continuation state. Calling angular_mode
# repeatedly would restart at c=0 and would not test a closed continuation path.
using JiangHan
using LinearAlgebra
using Printf

const JH = JiangHan
BLAS.set_num_threads(1)

function option(name, default)
    prefix = "--" * name * "="
    index = findfirst(argument -> startswith(argument, prefix), ARGS)
    isnothing(index) ? default : ARGS[index][(length(prefix) + 1):end]
end

const OUTPUT = abspath(option("output-dir", "output/imaginary_frequency"))
mkpath(OUTPUT)

function csv_field(value)
    text = string(value)
    occursin(r"[,\"\n]", text) ? "\"" * replace(text, '"' => "\"\"") * "\"" : text
end

function csv_row(io, values)
    println(io, join(csv_field.(values), ','))
    flush(io)
end

"""Finite spectral matrix; scalar even parity separates l=0,2 from odd modes."""
function matrix(s, m, c, degree; even = false)
    operator = JH.angular_matrix(s, m, ComplexF64(c), degree)
    even ? operator[1:2:end, 1:2:end] : operator
end

function eigensystem(s, m, c, degree; even = false)
    eigen(matrix(s, m, c, degree; even))
end

"""Phase-independent matching, with distinct assignments for two tracked modes."""
function match_columns(vectors, previous)
    overlaps = abs.(previous' * vectors)
    if size(previous, 2) == 1
        return [argmax(view(overlaps, 1, :))]
    end
    size(previous, 2) == 2 || error("This diagnostic tracks one or two modes")
    best_score = -Inf
    selected = (0, 0)
    for first in axes(overlaps, 2), second in axes(overlaps, 2)
        first == second && continue
        score = overlaps[1, first] + overlaps[2, second]
        if score > best_score
            best_score = score
            selected = (first, second)
        end
    end
    collect(selected)
end

function eigenpair_residual(s, m, c, degree, value, vector; even = false)
    operator = matrix(s, m, c, degree; even)
    norm(operator * vector - value * vector) /
    ((opnorm(operator, Inf) + abs(value)) * norm(vector))
end

"""Padding into a larger matrix detects spectral leakage beyond the truncation."""
function extended_residual(s, m, c, degree, value, vector; even = false)
    operator = matrix(s, m, c, degree + 8; even)
    extended = zeros(ComplexF64, size(operator, 1))
    extended[eachindex(vector)] .= vector
    norm(operator * extended - value * extended) / max(1.0, abs(value))
end

function spherical_vectors(s, m, degrees, degree; even = false)
    size = length(max(abs(s), abs(m)):degree)
    vectors = zeros(ComplexF64, even ? cld(size, 2) : size, length(degrees))
    for (column, l) in enumerate(degrees)
        offset = l - max(abs(s), abs(m))
        even && isodd(offset) && error("Requested mode is outside the even sector")
        vectors[(even ? div(offset, 2) : offset) + 1, column] = 1
    end
    vectors
end

"""
Continue saved eigenvectors along an explicit path using absolute Hermitian
overlap only for matching. Eigenvalue derivatives below use the bilinear form
appropriate to this complex symmetric, generally non-Hermitian operator.
"""
function track_path(s, m, degree, points, initial_vectors; even = false, callback = nothing)
    previous = copy(initial_vectors)
    values = zeros(ComplexF64, size(previous, 2))
    minimum_overlap = 1.0
    maximum_residual = 0.0
    for (index, c) in enumerate(points)
        spectrum = eigensystem(s, m, c, degree; even)
        selected = match_columns(spectrum.vectors, previous)
        vectors = spectrum.vectors[:, selected]
        values = spectrum.values[selected]
        overlaps = abs.(diag(previous' * vectors))
        minimum_overlap = min(minimum_overlap, minimum(overlaps))
        residual = maximum(
            eigenpair_residual(s, m, c, degree, values[j], vectors[:, j]; even) for
            j in eachindex(values)
        )
        maximum_residual = max(maximum_residual, residual)
        isnothing(callback) || callback(index, c, values, vectors, minimum(overlaps), residual)
        previous = vectors
    end
    (; values, vectors = previous, minimum_overlap, maximum_residual)
end

function radial_track(s, l, m, c, degree; step = 0.125, even = false)
    count = max(2, ceil(Int, abs(c) / step))
    points = [c * t for t in range(0.0, 1.0; length = count + 1)[2:end]]
    initial = spherical_vectors(s, m, [l], degree; even)
    track_path(s, m, degree, points, initial; even)
end

"""Hellmann-Feynman derivative using transpose(v), not adjoint(v)."""
function eigenvalue_derivative(s, m, c, degree, vector; even = false)
    zero_matrix = matrix(s, m, 0.0, degree; even)
    plus_matrix = matrix(s, m, 1.0, degree; even)
    minus_matrix = matrix(s, m, -1.0, degree; even)
    linear = (plus_matrix - minus_matrix) / 2
    quadratic = (plus_matrix + minus_matrix - 2zero_matrix) / 2
    derivative_matrix = linear + 2c * quadratic
    sum(vector .* (derivative_matrix * vector)) / sum(vector .* vector)
end

function local_cr(s, m, c, degree, vector; even = false, radius = 0.1, rayleigh = false)
    function local_value(z)
        spectrum = eigensystem(s, m, z, degree; even)
        index = argmax(abs.(spectrum.vectors' * vector))
        if rayleigh
            # LAPACK's eigenvalue backward-error scale is ||H||, which may be
            # much larger than |A|. Re-evaluate the selected value on the newly
            # computed vector; do not reuse the center value or its derivative.
            selected = spectrum.vectors[:, index]
            operator = matrix(s, m, z, degree; even)
            return sum(selected .* (operator * selected)) / sum(selected .* selected)
        end
        spectrum.values[index]
    end
    derivative = eigenvalue_derivative(s, m, c, degree, vector; even)
    cauchy_riemann_check(local_value, c; radius, derivative)
end

"""Keep raw CR failures visible while testing their eigensolver-noise hypothesis."""
function cr_refinement_cases()
    magnitudes =
        parse.(Float64, split(option("magnitudes", "0.0001,0.01,0.1,1,5,10,30,100"), ','))
    open(joinpath(OUTPUT, "angular_cr_refinement.csv"), "w") do io
        csv_row(
            io,
            (
                "s",
                "l",
                "m",
                "c_im",
                "degree",
                "raw_cr_passed",
                "raw_acceptance_ratio",
                "rayleigh_cr_passed",
                "rayleigh_acceptance_ratio",
                "rayleigh_cr_residual",
                "rayleigh_derivative_error",
                "bilinear_self_overlap",
            ),
        )
        for (s, l, m) in ((-2, 2, 2), (0, 0, 0), (0, 2, 0)),
            magnitude in magnitudes,
            sign in (-1, 1)

            c = complex(0.0, sign * magnitude)
            degree = max(l + 24, ceil(Int, 4sqrt(magnitude) + 20))
            even = iszero(s) && iszero(m)
            result = radial_track(s, l, m, c, degree; even)
            vector = result.vectors[:, 1]
            radius = min(0.1, max(0.01, magnitude / 10))
            raw = local_cr(s, m, c, degree, vector; even, radius)
            refined = local_cr(s, m, c, degree, vector; even, radius, rayleigh = true)
            csv_row(
                io,
                (
                    s,
                    l,
                    m,
                    imag(c),
                    degree,
                    raw.passed,
                    raw.acceptance_ratio,
                    refined.passed,
                    refined.acceptance_ratio,
                    refined.residual,
                    refined.derivative_error,
                    abs(sum(vector .* vector)),
                ),
            )
        end
    end
end

"""
Characteristic determinant and A/c derivatives for the scalar even tridiagonal
block. This independent high-precision recurrence avoids subtracting two nearly
coincident Float64 eigenvalues when refining the exceptional point.
"""
function scalar_characteristic(c, A, degree)
    H = JH.angular_matrix(0, 0, c, degree)[1:2:end, 1:2:end]
    H0 = JH.angular_matrix(0, 0, zero(c), degree)[1:2:end, 1:2:end]
    Hc = 2 * (H - H0) / c
    # Entries are P, P_A, P_AA, P_c, P_Ac.
    older = (zero(c), zero(c), zero(c), zero(c), zero(c))
    previous = (one(c), zero(c), zero(c), zero(c), zero(c))
    for j in axes(H, 1)
        q = H[j, j] - A
        qc = Hc[j, j]
        r = j == 1 ? zero(c) : H[j - 1, j] ^ 2
        rc = j == 1 ? zero(c) : 2H[j - 1, j] * Hc[j - 1, j]
        p, pa, paa, pc, pac = previous
        o, oa, oaa, oc, oac = older
        current = (
            q * p - r * o,
            -p + q * pa - r * oa,
            -2pa + q * paa - r * oaa,
            qc * p + q * pc - rc * o - r * oc,
            -pc + qc * pa + q * pac - rc * oa - r * oac,
        )
        older, previous = previous, current
    end
    previous
end

function high_precision_exceptional_cases()
    setprecision(BigFloat, 192) do
        open(joinpath(OUTPUT, "angular_ep_high_precision.csv"), "w") do io
            csv_row(
                io,
                (
                    "bits",
                    "degree",
                    "c_re",
                    "c_im",
                    "A_re",
                    "A_im",
                    "last_newton_step",
                    "previous_c_difference",
                    "iterations",
                ),
            )
            previous = nothing
            for degree in (12, 16, 24, 32, 40)
                c = Complex{BigFloat}(2.6016706928903166 + 1.8247707492088059im)
                A = Complex{BigFloat}(1.70518009141246 - 4.22018634835637im)
                last_step = BigFloat(Inf)
                count = 0
                for iteration = 1:15
                    p, pa, paa, pc, pac = scalar_characteristic(c, A, degree)
                    correction = [pc pa; pac paa] \ [-p, -pa]
                    c += correction[1]
                    A += correction[2]
                    count = iteration
                    last_step = maximum(abs, correction)
                    last_step < big"1e-50" && break
                end
                csv_row(
                    io,
                    (
                        192,
                        degree,
                        real(c),
                        imag(c),
                        real(A),
                        imag(A),
                        last_step,
                        isnothing(previous) ? "" : abs(c - previous),
                        count,
                    ),
                )
                previous = c
            end
        end
    end
end

"""Correct an independently selected Float64 eigenpair at 192-bit precision."""
function refined_angular_mode(s, l, m, c, degree)
    seed_value, seed_vector = JH.angular_eigenpair(s, l, m, ComplexF64(c), degree)
    value = Complex{BigFloat}(seed_value)
    vector = Complex{BigFloat}.(seed_vector)
    parameter = Complex{BigFloat}(c)
    operator = JH.angular_matrix(s, m, parameter, degree)
    for _ = 1:12
        residual = operator * vector - value * vector
        norm(residual) < big"1e-48" * max(one(BigFloat), abs(value)) && break
        bordered = [operator - value * I -vector; vector' zero(value)]
        correction = bordered \ vcat(-residual, zero(value))
        vector += correction[1:(end - 1)]
        value += correction[end]
        vector /= norm(vector)
    end
    vector = JH.normalize_angular_eigenvector(vector)
    residual_error = norm(operator * vector - value * vector) / max(one(BigFloat), abs(value))
    residual_error < big"1e-45" || error("High-precision eigenpair correction failed")
    JH.AngularMode{BigFloat}(
        s,
        l,
        m,
        parameter,
        value,
        value + parameter ^ 2 - 2m * parameter,
        vector,
        max(abs(s), abs(m)),
        residual_error,
    )
end

function point_diagnostics(mode, x)
    s, m, c, A = mode.s, mode.m, mode.c, mode.A
    y = zero(c)
    d = zero(c)
    d2 = zero(c)
    sum_absolute_values = zero(real(c))
    for j in eachindex(mode.coefficients)
        l = mode.lmin + j - 1
        basis, first_derivative = JH.spherical_pair(s, l, m, x)
        second_derivative =
            (
                2x * first_derivative -
                (s + l * (l + 1) - s * (s + 1) - (m + s * x) ^ 2 / (1 - x * x)) * basis
            ) / (1 - x * x)
        coefficient = mode.coefficients[j]
        y += coefficient * basis
        d += coefficient * first_derivative
        d2 += coefficient * second_derivative
        sum_absolute_values += abs(coefficient * basis)
    end
    terms = (
        (1 - x * x) * d2,
        -2x * d,
        ((c * x) ^ 2 - 2c * s * x + s + A - (m + s * x) ^ 2 / (1 - x * x)) * y,
    )
    scale = max(maximum(abs, terms), floatmin(typeof(real(y))))
    (;
        value = y,
        absolute_residual = abs(sum(terms)),
        relative_residual = abs(sum(terms)) / scale,
        summation_condition = sum_absolute_values / max(abs(y), floatmin(typeof(real(y)))),
    )
end

"""Resolve small point values separately from well-converged eigenvalues."""
function pointwise_precision_cases()
    lower_degree, upper_degree = parse.(Int, split(option("pointwise-degrees", "160,192"), ','))
    setprecision(BigFloat, 192) do
        open(joinpath(OUTPUT, "angular_pointwise_precision.csv"), "w") do io
            csv_row(
                io,
                (
                    "s",
                    "l",
                    "m",
                    "c_im",
                    "x",
                    "float64_abs_value",
                    "reference_abs_value",
                    "float64_value_relative_error",
                    "promoted_coefficients_relative_error",
                    "float64_summation_relative_error",
                    "float64_ode_relative_residual",
                    "float64_ode_absolute_residual",
                    "reference_ode_relative_residual",
                    "reference_ode_absolute_residual",
                    "float64_summation_condition",
                    "reference_degree_value_difference",
                    "reference_degree_A_difference",
                    "reference_matrix_residual",
                    "reference_tail_norm",
                    "lower_degree",
                    "upper_degree",
                ),
            )
            for (s, l, m) in ((-2, 2, 2), (0, 0, 0), (0, 2, 0))
                parameter = 100.0im
                mode = angular_mode(s, l, m, parameter)
                promoted = JH.AngularMode{BigFloat}(
                    s,
                    l,
                    m,
                    Complex{BigFloat}(mode.c),
                    Complex{BigFloat}(mode.A),
                    Complex{BigFloat}(mode.lambda),
                    Complex{BigFloat}.(mode.coefficients),
                    mode.lmin,
                    BigFloat(mode.error),
                )
                smaller = refined_angular_mode(s, l, m, parameter, lower_degree)
                reference = refined_angular_mode(s, l, m, parameter, upper_degree)
                for x in (-0.8, -0.7, 0.0, 0.23, 0.7, 0.8, 0.9)
                    ordinary = point_diagnostics(mode, x)
                    promoted_point = point_diagnostics(promoted, BigFloat(x))
                    accurate = point_diagnostics(reference, BigFloat(x))
                    small = point_diagnostics(smaller, BigFloat(x))
                    scale = abs(accurate.value)
                    csv_row(
                        io,
                        (
                            s,
                            l,
                            m,
                            imag(parameter),
                            x,
                            abs(ordinary.value),
                            scale,
                            abs(ordinary.value - accurate.value) / scale,
                            abs(promoted_point.value - accurate.value) / scale,
                            abs(ordinary.value - promoted_point.value) / scale,
                            ordinary.relative_residual,
                            ordinary.absolute_residual,
                            accurate.relative_residual,
                            accurate.absolute_residual,
                            ordinary.summation_condition,
                            abs(small.value - accurate.value) / scale,
                            abs(smaller.A - reference.A) / abs(reference.A),
                            reference.error,
                            norm(reference.coefficients[(end - 3):end]),
                            lower_degree,
                            upper_degree,
                        ),
                    )
                end
            end
        end
    end
end

function imaginary_cases()
    magnitudes =
        parse.(Float64, split(option("magnitudes", "0.0001,0.01,0.1,1,5,10,30,100"), ','))
    open(joinpath(OUTPUT, "angular_pure_imaginary.csv"), "w") do io
        csv_row(
            io,
            (
                "s",
                "l",
                "m",
                "c_im",
                "status",
                "A_re",
                "A_im",
                "api_degree",
                "api_reported_error",
                "matrix_residual",
                "extended_residual",
                "ode_residual",
                "reference_degree",
                "reference_L8_difference",
                "reference_L16_difference",
                "half_step_difference",
                "api_reference_difference",
                "minimum_step_overlap",
                "cr_passed",
                "cr_residual",
                "cr_derivative_error",
                "cr_acceptance_ratio",
                "seconds",
                "error",
            ),
        )
        for (s, l, m) in ((-2, 2, 2), (0, 0, 0), (0, 2, 0)),
            magnitude in magnitudes,
            sign in (-1, 1)

            c = complex(0.0, sign * magnitude)
            println("Pure imaginary angular case: ", (s, l, m, c))
            flush(stdout)
            started = time()
            try
                mode = angular_mode(s, l, m, c)
                degree = mode.lmin + length(mode.coefficients) - 1
                reference_degree = max(l + 24, ceil(Int, 4sqrt(magnitude) + 20))
                even = iszero(s) && iszero(m)
                reference = radial_track(s, l, m, c, reference_degree; even)
                larger = radial_track(s, l, m, c, reference_degree + 8; even)
                largest = radial_track(s, l, m, c, reference_degree + 16; even)
                finer = radial_track(s, l, m, c, reference_degree; step = 0.0625, even)
                scale = max(1.0, abs(reference.values[1]))
                cr = local_cr(
                    s,
                    m,
                    c,
                    reference_degree,
                    reference.vectors[:, 1];
                    even,
                    radius = min(0.1, max(0.01, magnitude / 10)),
                )
                csv_row(
                    io,
                    (
                        s,
                        l,
                        m,
                        imag(c),
                        "ok",
                        real(mode.A),
                        imag(mode.A),
                        degree,
                        mode.error,
                        eigenpair_residual(s, m, c, degree, mode.A, mode.coefficients),
                        extended_residual(s, m, c, degree, mode.A, mode.coefficients),
                        maximum(angular_residual(mode, x) for x in (-0.7, 0.23, 0.8)),
                        reference_degree,
                        abs(reference.values[1] - larger.values[1]) / scale,
                        abs(reference.values[1] - largest.values[1]) / scale,
                        abs(reference.values[1] - finer.values[1]) / scale,
                        abs(mode.A - reference.values[1]) / scale,
                        reference.minimum_overlap,
                        cr.passed,
                        cr.residual,
                        cr.derivative_error,
                        cr.acceptance_ratio,
                        time() - started,
                        "",
                    ),
                )
            catch exception
                csv_row(
                    io,
                    (s, l, m, imag(c), "error", fill("", 18)..., sprint(showerror, exception)),
                )
            end
        end
    end
end

"""Select the two nearby even eigenvalues; their squared gap is single valued."""
function exceptional_pair(c, degree; target = 4.0 - 4.5im, s = 0, m = 0, even = true)
    spectrum = eigensystem(s, m, c, degree; even)
    indices = sortperm(abs.(spectrum.values .- target))[1:2]
    spectrum.values[indices], spectrum.vectors[:, indices]
end

function exceptional_point(
    degree;
    s = 0,
    m = 0,
    even = true,
    seed = 1.82 + 2.60im,
    target_seed = 4.0 - 4.5im,
)
    # This seed only chooses a search basin. The recorded point is solved from
    # the finite spectral discriminant, then independently checked as L grows.
    c = seed
    target = target_seed
    history = NamedTuple[]
    for iteration = 1:20
        values, vectors = exceptional_pair(c, degree; target, s, m, even)
        target = sum(values) / 2
        discriminant = (values[1] - values[2]) ^ 2
        step = 1e-5
        plus, _ = exceptional_pair(c + step, degree; target, s, m, even)
        minus, _ = exceptional_pair(c - step, degree; target, s, m, even)
        derivative = ((plus[1] - plus[2]) ^ 2 - (minus[1] - minus[2]) ^ 2) / (2step)
        correction = discriminant / derivative
        push!(history, (; iteration, c, target, discriminant, derivative, correction))
        c -= correction
        abs(correction) < 3e-14 && break
    end
    values, vectors = exceptional_pair(c, degree; target, s, m, even)
    gap = abs(values[1] - values[2])
    residual =
        maximum(eigenpair_residual(s, m, c, degree, values[j], vectors[:, j]; even) for j = 1:2)
    self_overlap = maximum(abs(sum(vectors[:, j] .* vectors[:, j])) for j = 1:2)
    (; c, values, vectors, gap, residual, self_overlap, history)
end

function exceptional_cases(; spin = false)
    s, m = spin ? (-2, 2) : (0, 0)
    labels = spin ? [2, 3] : [0, 2]
    prefix = spin ? "angular_spin" : "angular"
    even = !spin
    seed = spin ? 0.03037251127178113 + 2.952098134825285im : 1.82 + 2.60im
    target_seed = spin ? 11.741793436587885 - 5.225648507416089im : 4.0 - 4.5im
    points = Dict{Int, Any}()
    open(joinpath(OUTPUT, "$(prefix)_ep_convergence.csv"), "w") do io
        csv_row(
            io,
            (
                "degree",
                "c_re",
                "c_im",
                "mean_A_re",
                "mean_A_im",
                "eigenvalue_gap",
                "matrix_residual",
                "bilinear_self_overlap",
                "previous_c_difference",
                "iterations",
            ),
        )
        previous = nothing
        for degree in (12, 16, 24, 32, 40)
            point = exceptional_point(degree; s, m, even, seed, target_seed)
            points[degree] = point
            csv_row(
                io,
                (
                    degree,
                    real(point.c),
                    imag(point.c),
                    real(sum(point.values) / 2),
                    imag(sum(point.values) / 2),
                    point.gap,
                    point.residual,
                    point.self_overlap,
                    isnothing(previous) ? NaN : abs(point.c - previous),
                    length(point.history),
                ),
            )
            previous = point.c
        end
    end
    center = points[40].c
    open(joinpath(OUTPUT, "$(prefix)_metadata.txt"), "w") do metadata
        println(metadata, "s=$s; m=$m; tracked labels=$labels; even parity block=$even")
        println(
            metadata,
            "CSV A0 denotes tracked l=$(labels[1]); A2 denotes tracked l=$(labels[2]).",
        )
        println(metadata, "Loop center = $center; radius = 0.3; counterclockwise orientation.")
        println(
            metadata,
            "CR stencils recompute each local eigensystem; Rayleigh value refinement = $spin.",
        )
        println(metadata, "A0/A2 are trajectory labels, not sorted eigenvalue positions.")
    end
    open(joinpath(OUTPUT, "$(prefix)_monodromy.csv"), "w") do summary
        csv_row(
            summary,
            (
                "degree",
                "steps_per_turn",
                "radius",
                "turns",
                "start_c_re",
                "start_c_im",
                "start_A0_re",
                "start_A0_im",
                "start_A2_re",
                "start_A2_im",
                "end_A0_re",
                "end_A0_im",
                "end_A2_re",
                "end_A2_im",
                "same_sheet_error",
                "swapped_sheet_error",
                "same_vector_overlap",
                "swapped_vector_overlap",
                "minimum_step_overlap",
                "maximum_matrix_residual",
                "maximum_extended_residual",
                "discriminant_winding",
                "cr_all_passed",
                "cr_max_acceptance_ratio",
                "direct_endpoint_A0_difference",
            ),
        )
        for degree in (24, 32, 40), steps in (96, 192)
            radius = 0.3
            start = center + radius
            approach = [t * start for t in range(0.0, 1.0; length = 129)[2:end]]
            initial = spherical_vectors(s, m, labels, degree; even)
            approach_result = track_path(s, m, degree, approach, initial; even)
            first_values = copy(approach_result.values)
            first_vectors = copy(approach_result.vectors)
            path = [
                center + radius * cis(theta) for
                theta in range(0.0, 4pi; length = 2steps + 1)[2:end]
            ]
            # Avoid exp(4πi)'s representational drift at the closure points.
            path[steps] = start
            path[2steps] = start
            previous_discriminant = (first_values[1] - first_values[2]) ^ 2
            winding_angle = 0.0
            cr_passed = true
            cr_ratio = 0.0
            maximum_extended = 0.0
            minimum_overlap = 1.0
            maximum_residual = 0.0
            trace_path = joinpath(OUTPUT, "$(prefix)_loop_L$(degree)_N$(steps).csv")
            open(trace_path, "w") do trace
                csv_row(
                    trace,
                    (
                        "step",
                        "turn_fraction",
                        "c_re",
                        "c_im",
                        "A0_re",
                        "A0_im",
                        "A2_re",
                        "A2_im",
                        "step_overlap",
                        "matrix_residual",
                        "discriminant_argument_sum",
                    ),
                )
                function observe(index, c, values, vectors, overlap, residual)
                    discriminant = (values[1] - values[2]) ^ 2
                    winding_angle += angle(discriminant / previous_discriminant)
                    previous_discriminant = discriminant
                    minimum_overlap = min(minimum_overlap, overlap)
                    maximum_residual = max(maximum_residual, residual)
                    maximum_extended = max(
                        maximum_extended,
                        maximum(
                            extended_residual(s, m, c, degree, values[j], vectors[:, j]; even) for j = 1:2
                        ),
                    )
                    if index % div(steps, 8) == 0
                        for j = 1:2
                            cr = local_cr(
                                s,
                                m,
                                c,
                                degree,
                                vectors[:, j];
                                even,
                                radius = radius / 4,
                                rayleigh = spin,
                            )
                            cr_passed &= cr.passed
                            cr_ratio = max(cr_ratio, cr.acceptance_ratio)
                        end
                    end
                    csv_row(
                        trace,
                        (
                            index,
                            index / steps,
                            real(c),
                            imag(c),
                            real(values[1]),
                            imag(values[1]),
                            real(values[2]),
                            imag(values[2]),
                            overlap,
                            residual,
                            winding_angle,
                        ),
                    )
                    if index % steps == 0
                        same_error = maximum(abs.(values - first_values))
                        swap_error = maximum(abs.(values - reverse(first_values)))
                        same_overlap = minimum(abs.(diag(first_vectors' * vectors)))
                        swap_overlap =
                            minimum(abs.(diag(reverse(first_vectors; dims = 2)' * vectors)))
                        direct = angular_mode(s, labels[1], m, c).A
                        csv_row(
                            summary,
                            (
                                degree,
                                steps,
                                radius,
                                div(index, steps),
                                real(start),
                                imag(start),
                                real(first_values[1]),
                                imag(first_values[1]),
                                real(first_values[2]),
                                imag(first_values[2]),
                                real(values[1]),
                                imag(values[1]),
                                real(values[2]),
                                imag(values[2]),
                                same_error,
                                swap_error,
                                same_overlap,
                                swap_overlap,
                                minimum_overlap,
                                maximum_residual,
                                maximum_extended,
                                winding_angle / (2pi),
                                cr_passed,
                                cr_ratio,
                                abs(direct - values[1]),
                            ),
                        )
                    end
                end
                track_path(s, m, degree, path, first_vectors; even, callback = observe)
            end
        end
    end
    println("Numerical exceptional point (s=$s, m=$m, tracked labels=$labels): ", center)
end

function timing_probe()
    eigensystem(-2, 2, 2im, 24)
    open(joinpath(OUTPUT, "angular_timing_probe.csv"), "w") do io
        csv_row(
            io,
            (
                "c_im",
                "degree",
                "single_eigendecomposition_seconds",
                "api_two_truncation_estimate_seconds",
            ),
        )
        for magnitude in (10.0, 30.0, 100.0)
            degree = 2 + ceil(Int, 2magnitude) + 12
            elapsed = minimum(@elapsed(eigensystem(-2, 2, magnitude * im, degree)) for _ = 1:3)
            csv_row(io, (magnitude, degree, elapsed, elapsed * 2 * ceil(Int, 4magnitude)))
        end
    end
    point = exceptional_point(24)
    println("Probe exceptional point: ", point.c, "; gap=", point.gap)
end

section = option("section", "all")
section in
("all", "probe", "imaginary", "exceptional", "cr", "ep-high-precision", "pointwise", "spin") ||
    error("Unknown --section=$section")
section == "probe" && timing_probe()
section in ("all", "imaginary") && imaginary_cases()
section in ("all", "exceptional") && exceptional_cases()
section in ("all", "cr") && cr_refinement_cases()
section in ("all", "ep-high-precision") && high_precision_exceptional_cases()
section in ("all", "pointwise") && pointwise_precision_cases()
section in ("all", "spin") && exceptional_cases(; spin = true)
