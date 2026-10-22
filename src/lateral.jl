# Near an imaginary-frequency axis, local analyticity does not control the
# exponentially amplified admixture of the other boundary solution. Keep this
# slower, independently converged path separate from the real-frequency cache.

lateral_frequency(omega) =
    !iszero(real(omega)) &&
    !iszero(imag(omega)) &&
    (abs(real(omega)) <= abs(imag(omega)) / 4 || abs(omega) < 0.01)

# Balance the complete leading Iout/Iin ratio. Rotating exp(i*omega*r)
# alone misses the Coulomb power r^(2i*omega), which can contribute hundreds
# of decimal orders on a nearly imaginary frequency axis.
function balanced_infinity_seed(p::TeukolskyMode{T}, radius) where {T}
    angle = atan(imag(p.omega), abs(real(p.omega)))
    ray = -T(radius) * exp(-im * sign(real(p.omega)) * angle)
    v = copysign(T(radius), imag(ray))
    u = real(ray)
    sigma = -2im * p.epsilon * p.kappa
    power = 2im * p.epsilon - 2p.s
    for _ = 1:80
        x = complex(u, v)
        mismatch = real(sigma * x + power * log(-x))
        derivative = real(sigma + power / x)
        isfinite(derivative) && !iszero(derivative) ||
            throw(ConvergenceError("cannot balance the infinity boundary seed"))
        step = clamp(mismatch / derivative, -T(radius), T(radius))
        u -= step
        abs(step) <= 32eps(T) * max(one(T), abs(u)) && return complex(u, v)
    end
    throw(ConvergenceError("infinity boundary balance did not converge"))
end

function lateral_horizon_series(p::TeukolskyMode{T}, branch; tol) where {T}
    radius = T(0.7)
    previous = nothing
    index = abs(p.s + im * (p.epsilon + p.tau))
    minimum_order = max(128, 2ceil(Int, index) + 64)
    for order in (128, 256, 512, 1024, 2048, 4096, 8192)
        candidate = horizon_series(p, branch; order, tol)
        state = series_value(candidate, complex(-radius))
        value_tail = zero(T)
        first_tail = zero(T)
        second_tail = zero(T)
        for n = (order - 15):order
            term = abs(candidate.coefficients[n + 1]) * radius ^ n
            value_tail += term
            first_tail += n * term / radius
            second_tail += n * (n - 1) * term / radius ^ 2
        end
        # Compare like quantities: the polynomial tail must receive the same
        # Frobenius factor and its differentiated products as the full state.
        rho, sigma = candidate.exponent, candidate.exponential
        factor = abs(exp(rho * log(radius) - sigma * radius))
        logarithmic_first = sigma - rho / radius
        logarithmic_second = -rho / radius ^ 2
        tail_bounds =
            factor .* (
                value_tail,
                first_tail + abs(logarithmic_first) * value_tail,
                second_tail +
                2abs(logarithmic_first) * first_tail +
                abs(logarithmic_first ^ 2 + logarithmic_second) * value_tail,
            )
        relative_tail = maximum(zip(tail_bounds, state)) do (bound, value)
            iszero(value) ? (iszero(bound) ? zero(T) : T(Inf)) : bound / abs(value)
        end
        # Before the other Frobenius index, a tiny tail can grow again. Do not
        # mistake that quiet interval for convergence of the complete germ.
        if order >= minimum_order &&
           !isnothing(previous) &&
           all(isfinite, state) &&
           maximum(abs, state) > 0 &&
           relative_tail <= tol &&
           lateral_component_agreement(state, previous, tol)
            return LocalSeries{T}(
                :horizon,
                candidate.coefficients,
                candidate.exponent,
                candidate.exponential,
                radius,
                relative_tail,
            )
        end
        previous = state
    end
    throw(ConvergenceError("horizon germ did not converge; increase working precision"))
end

# For Im(omega)>0, Rup decays towards infinity. A cache miss must propagate
# inward from infinity, rather than outward from the nearest matching patch.
function lateral_upgoing_state(sol::RadialSolution{T}, x) where {T}
    p = sol.mode
    basis = sol.infinity[2]
    if sol.infinity_method == :asymptotic && abs(x) >= basis.radius
        return to_radial(p, complex(x), series_value(basis, complex(x)))
    end
    radius =
        sol.infinity_method == :hypergeometric ?
        max(T(8), T(p.l + 1) / (p.kappa * abs(p.omega))) : basis.radius
    seed = complex(-max(T(1.2) * radius, T(1.2) * abs(x)))
    initial = Tuple(Complex{T}.(series_value(basis, seed)))
    all(isfinite, initial) && maximum(abs, initial) > 0 ||
        throw(ConvergenceError("unresolved outgoing seed; increase working precision"))
    cr = check_local_analyticity(
        p,
        z -> series_value(basis, z),
        seed,
        initial,
        boundary_neighborhood(basis, seed);
        tol = sol.cr_tolerance,
        scalar = z -> series_scalar(basis, z),
    )
    cr.passed || throw(ConvergenceError("outgoing lateral seed failed CR check"))
    path, _, _, _ = continue_path(
        p,
        seed,
        initial,
        complex(x);
        tol = max(sol.tolerance / 100, 10eps(T)),
        order = sol.order,
        high_frequency = false,
        cr_tol = sol.cr_tolerance,
    )
    state = isempty(path) ? initial : patch_value(p, last(path), complex(x))
    to_radial(p, complex(x), state)
end

"""
A near-axis solution checked at two working precisions. Public values retain
its input floating-point type; the internal solutions retain their full range.
Use `guard=:off` only for explicit precision/algorithm experiments. Exact points
on the imaginary axis are outside this lateral guarantee.
"""
struct GuardedRadialSolution{T <: AbstractFloat, S}
    mode::TeukolskyMode{T}
    primary::S
    verification::S
    working_precision::Int
    tolerance::T
    connections_verified::Bool
end

# Read-only construction metadata remains available to existing diagnostics.
function Base.getproperty(sol::GuardedRadialSolution, name::Symbol)
    if name in
       (:mode, :primary, :verification, :working_precision, :tolerance, :connections_verified)
        return getfield(sol, name)
    end
    getproperty(getfield(sol, :primary), name)
end

Base.propertynames(sol::GuardedRadialSolution, private::Bool = false) = Tuple(
    unique((fieldnames(typeof(sol))..., propertynames(getfield(sol, :primary), private)...)),
)

function lateral_agreement(a, b, tolerance)
    all(isfinite, a) && all(isfinite, b) || return false
    scale = max(maximum(abs, a), maximum(abs, b))
    scale > 0 && maximum(abs.(a .- b)) <= tolerance * scale
end

function lateral_component_agreement(a, b, tolerance)
    all(isfinite, a) && all(isfinite, b) || return false
    all(zip(a, b)) do (u, v)
        scale = max(abs(u), abs(v))
        iszero(scale) || abs(u - v) <= tolerance * scale
    end
end

function with_lateral_precision(f, sol::GuardedRadialSolution)
    with_bigfloat_precision(f, sol.working_precision + 64)
end

function guarded_radial(
    p::TeukolskyMode{T};
    tol,
    match_x,
    order,
    infinity,
    high_frequency,
    max_steps,
    low_frequency_bits,
    low_frequency_order,
    low_frequency_tolerance,
    infinity_max_order,
    cr_tol,
) where {T}
    # The extra bits address recurrence conditioning and exponential transport,
    # rather than relaxing the requested tolerance or the independent CR test.
    transport_bits = imag(p.omega) > 0 ? 8 : 4
    initial_bits = max(192, 128 + ceil(Int, transport_bits * abs(imag(p.omega))))
    conditioning_magnitude =
        abs(imag(p.omega)) > 40 ? abs(imag(p.omega)) : max(0, -imag(p.omega))
    base_digits = 32 + ceil(Int, max(0, conditioning_magnitude - 20))
    initial_bits = abs(imag(p.omega)) > 40 ? max(initial_bits, 1024) : initial_bits
    initial_bits = max(initial_bits, ceil(Int, log2(10) * (base_digits + 8)) + 96)
    function construct(bits, digits; verification = false)
        with_bigfloat_precision(bits) do
            q = TeukolskyMode(
                p.s,
                p.l,
                p.m,
                BigFloat(p.a),
                Complex{BigFloat}(p.omega);
                lambda = Complex{BigFloat}(p.lambda),
            )
            internal_tolerance =
                min(BigFloat(tol) ^ 2, BigFloat(10) ^ (-digits)) *
                (verification ? big"1e-8" : one(BigFloat))
            solve_radial(
                q;
                tol = internal_tolerance,
                match_x,
                order = max(order, 80, 32 + ceil(Int, abs(imag(p.omega)))),
                infinity,
                high_frequency = false,
                max_steps,
                low_frequency_bits = max(low_frequency_bits, bits + 32),
                low_frequency_order = low_frequency_order + (verification ? 8 : 0),
                low_frequency_tolerance = isnothing(low_frequency_tolerance) ?
                                          internal_tolerance / 100 :
                                          min(
                    BigFloat(low_frequency_tolerance),
                    internal_tolerance / 100,
                ),
                infinity_max_order = (
                    isnothing(infinity_max_order) ? (abs(imag(p.omega)) > 40 ? 512 : 180) :
                    infinity_max_order
                ) + (verification && abs(imag(p.omega)) > 40 ? 128 : 0),
                # Retain the public input type's original CR threshold. The
                # extra precision controls propagation, not a stricter default
                # requirement on finite-difference phase cancellation.
                cr_tol = isnothing(cr_tol) ? BigFloat(500eps(T) ^ (T(4) / 5)) :
                         BigFloat(cr_tol),
                guard = :off,
            )
        end
    end
    last_failure = nothing
    for attempt = 0:3
        bits = initial_bits + 128attempt
        digits = base_digits + 8attempt
        @debug "Constructing lateral precision pair" bits digits
        local primary, verification
        try
            primary = construct(bits, digits)
            verification = construct(bits + 64, digits; verification = true)
        catch exception
            exception isa ConvergenceError || rethrow()
            last_failure = exception
            @debug "Retrying lateral construction" bits digits exception
            continue
        end
        # Changing truncation tolerance also changes the infinity seed and the
        # accepted germ/patch orders: shared truncation bias must not masquerade
        # as agreement obtained by merely repeating identical coefficients.
        accepted, connections_verified = try
            with_bigfloat_precision(bits + 64) do
                # Check the requested boundary normalization as well as the states;
                # a normalized/projective comparison alone can hide an amplitude error.
                connection_ok = lateral_component_agreement(
                    primary.connection,
                    verification.connection,
                    BigFloat(tol) / 8,
                )
                @debug "Lateral connection convergence" bits digits passed = connection_ok errors =
                    join(
                        [
                            Float64(abs(a - b) / max(abs(a), abs(b))) for
                            (a, b) in zip(primary.connection, verification.connection)
                        ],
                        ", ",
                    )
                ok = true
                for r in (3, 5, 10), branch in (:in, :up)
                    radius = max(BigFloat(r), 1 + verification.mode.kappa + big"0.1")
                    a = radial(primary, branch, radius)
                    b = radial(verification, branch, radius)
                    passed = lateral_component_agreement(a, b, BigFloat(tol) / 8)
                    @debug "Lateral state convergence" r branch passed error = Float64(
                        maximum(abs.(a .- b)) / max(maximum(abs, a), maximum(abs, b)),
                    )
                    ok &= passed
                end
                ok, connection_ok
            end
        catch exception
            exception isa ConvergenceError || rethrow()
            last_failure = exception
            @debug "Retrying lateral acceptance queries" bits digits exception
            continue
        end
        # Small reflected amplitudes can be unresolved while both normalized
        # boundary solutions are accurate. Keep their separate API checks;
        # they must not prevent evaluation of the verified physical states.
        accepted && return GuardedRadialSolution(
            p,
            primary,
            verification,
            bits,
            T(tol),
            connections_verified,
        )
    end
    throw(
        ConvergenceError(
            "lateral boundary solutions failed independent precision convergence" *
            (isnothing(last_failure) ? "" : ": " * sprint(showerror, last_failure)),
        ),
    )
end

function lateral_convert(::Type{T}, state; tolerance = T(1e-13)) where {T}
    converted = map(Complex{T}, state)
    all(isfinite, converted) ||
        throw(ConvergenceError("physical state exceeds output range; use BigFloat inputs"))
    for (a, b) in zip(state, converted)
        abs(a - b) <= tolerance * abs(a) ||
            throw(ConvergenceError("output rounding exceeds tolerance; use BigFloat inputs"))
        !iszero(a) &&
            iszero(b) &&
            throw(
                ConvergenceError("physical state underflows output range; use BigFloat inputs"),
            )
    end
    converted
end

function lateral_radius(sol::GuardedRadialSolution{T}, radius::Real) where {T}
    r = T(radius)
    isfinite(r) && r > 1 + sol.mode.kappa ||
        throw(DomainError(r, "radial evaluation requires finite r > rplus"))
    r
end

function radial(
    sol::GuardedRadialSolution{T},
    branch::Symbol,
    r::Real;
    normalization = :paper,
) where {T}
    r = lateral_radius(sol, r)
    with_lateral_precision(sol) do
        a = radial(sol.primary, branch, BigFloat(r); normalization)
        b = radial(sol.verification, branch, BigFloat(r); normalization)
        lateral_component_agreement(a, b, BigFloat(sol.tolerance) / 4) || throw(
            ConvergenceError(
                "lateral query failed precision convergence at r=$r; use higher precision",
            ),
        )
        lateral_convert(T, b; tolerance = sol.tolerance / 4)
    end
end

(sol::GuardedRadialSolution)(branch::Symbol, r::Real; kwargs...) =
    radial(sol, branch, r; kwargs...)
radial(sol::GuardedRadialSolution, branch::Symbol, radii::AbstractArray; kwargs...) =
    map(r -> radial(sol, branch, r; kwargs...), radii)

function radial!(
    out::AbstractMatrix{Complex{T}},
    sol::GuardedRadialSolution{T},
    radii::AbstractVector{<:Real};
    normalization = :paper,
) where {T}
    Base.require_one_based_indexing(out, radii)
    size(out) == (6, length(radii)) ||
        throw(DimensionMismatch("radial! output must have size (6, length(radii))"))
    Base.mightalias(out, radii) &&
        throw(ArgumentError("radial! output and radii must not share storage"))
    normalization in (:paper, :unit) || throw(ArgumentError("invalid normalization"))
    for (column, r) in enumerate(radii)
        incoming = radial(sol, :in, r; normalization)
        outgoing = radial(sol, :up, r; normalization)
        for j = 1:3
            out[j, column] = incoming[j]
            out[j + 3, column] = outgoing[j]
        end
    end
    out
end

function amplitudes(sol::GuardedRadialSolution{T}; normalization = :paper) where {T}
    with_lateral_precision(sol) do
        a = amplitudes(sol.primary; normalization)
        b = amplitudes(sol.verification; normalization)
        lateral_component_agreement(values(a), values(b), BigFloat(sol.tolerance) / 4) ||
            throw(ConvergenceError("lateral amplitudes failed precision convergence"))
        NamedTuple{keys(b)}(lateral_convert(T, values(b); tolerance = sol.tolerance / 4))
    end
end

function connection_coefficients(sol::GuardedRadialSolution{T}) where {T}
    with_lateral_precision(sol) do
        a = connection_coefficients(sol.primary)
        b = connection_coefficients(sol.verification)
        lateral_component_agreement(values(a), values(b), BigFloat(sol.tolerance) / 4) || throw(
            ConvergenceError("lateral connection coefficients failed precision convergence"),
        )
        NamedTuple{keys(b)}(lateral_convert(T, values(b); tolerance = sol.tolerance / 4))
    end
end

function analyticity_report(sol::GuardedRadialSolution)
    a = analyticity_report(sol.primary)
    b = analyticity_report(sol.verification)
    merge(
        b,
        (
            checks = a.checks + b.checks,
            max_residual = max(a.max_residual, b.max_residual),
            tolerance = max(a.tolerance, b.tolerance),
            max_acceptance_ratio = max(a.max_acceptance_ratio, b.max_acceptance_ratio),
            working_precision = sol.working_precision,
            verification_precision = sol.working_precision + 64,
            connections_verified = sol.connections_verified,
        ),
    )
end

function basis_value(sol::GuardedRadialSolution, j::Int, x)
    with_lateral_precision(sol) do
        a = basis_value(sol.primary, j, x)
        b = basis_value(sol.verification, j, x)
        lateral_component_agreement(a, b, BigFloat(sol.tolerance) / 4) ||
            throw(ConvergenceError("lateral auxiliary basis failed precision convergence"))
        b
    end
end

function radial_derivatives(
    sol::GuardedRadialSolution{T},
    branch,
    r,
    n::Integer = 2;
    normalization = :paper,
) where {T}
    r = lateral_radius(sol, r)
    with_lateral_precision(sol) do
        a = radial_derivatives(sol.primary, branch, BigFloat(r), n; normalization)
        b = radial_derivatives(sol.verification, branch, BigFloat(r), n; normalization)
        lateral_component_agreement(a, b, BigFloat(sol.tolerance) / 4) ||
            throw(ConvergenceError("lateral higher derivatives failed precision convergence"))
        lateral_convert(T, b; tolerance = sol.tolerance / 4)
    end
end

function checked_lateral_quantity(f, sol::GuardedRadialSolution{T}, description) where {T}
    with_lateral_precision(sol) do
        a, b = f(sol.primary), f(sol.verification)
        lateral_component_agreement((a,), (b,), BigFloat(sol.tolerance) / 4) ||
            throw(ConvergenceError("lateral $description failed precision convergence"))
        only(lateral_convert(T, (b,); tolerance = sol.tolerance / 4))
    end
end

wronskian(sol::GuardedRadialSolution, r; normalization = :paper) =
    checked_lateral_quantity(sol, "Wronskian") do reference
        lateral_radius(sol, r)
        normalization in (:paper, :unit) || throw(ArgumentError("invalid normalization"))
        # Direct products at a distant radius may lose hundreds of digits.
        # The independently verified connection gives the same Abel invariant
        # without subtracting two exponentially large physical states.
        h1, _, i1, i2 = normalization_factors(reference.mode)
        value = 2im * reference.mode.omega * reference.connection[1] * i1
        normalization == :paper ? value * i2 : value / h1
    end

green_function(sol::GuardedRadialSolution, r, rprime) =
    checked_lateral_quantity(sol, "Green function") do reference
        green_function(
            reference,
            BigFloat(lateral_radius(sol, r)),
            BigFloat(lateral_radius(sol, rprime)),
        )
    end

boundary_determinant(sol::GuardedRadialSolution; rho_h = 0, rho_inf = 0) =
    checked_lateral_quantity(sol, "boundary determinant") do reference
        boundary_determinant(reference; rho_h, rho_inf)
    end

# The overlap used to resolve scattering coefficients need not be a real
# physical query point. Both germs and the continuation remain on one bank.
function lateral_connection_states(
    p::TeukolskyMode{T},
    horizon,
    infinity,
    seeds;
    tol,
    order,
    cr_tol,
    max_steps,
) where {T}
    point = complex(T(0.4), copysign(T(0.4), imag(seeds[3][1])))
    states = NTuple{2, Complex{T}}[]
    count = 0
    maximum_residual = zero(T)
    maximum_ratio = zero(T)
    for j = 1:4
        if j <= 2
            basis = horizon[j]
            abs(point) < basis.radius || throw(
                ConvergenceError(
                    "complex connection point lies outside the checked horizon germ",
                ),
            )
            state = series_value(basis, point)
            check = check_local_analyticity(
                p,
                z -> series_value(basis, z),
                point,
                state,
                boundary_neighborhood(basis, point);
                tol = cr_tol,
                scalar = z -> series_scalar(basis, z),
            )
            check.passed || throw(ConvergenceError("complex matching germ failed CR check"))
            push!(states, (state[1], state[2]))
            count += 1
            maximum_residual = max(maximum_residual, T(check.residual))
            maximum_ratio = max(maximum_ratio, T(check.acceptance_ratio))
        else
            seed, initial = seeds[j]
            _, state, _, check = continue_path(
                p,
                seed,
                initial,
                point;
                tol,
                order,
                high_frequency = false,
                max_steps,
                cr_tol,
            )
            push!(states, state)
            count += check.checks
            maximum_residual = max(maximum_residual, check.max_residual)
            maximum_ratio = max(maximum_ratio, check.max_acceptance_ratio)
        end
    end
    point,
    Tuple(states),
    (checks = count, max_residual = maximum_residual, max_acceptance_ratio = maximum_ratio)
end
