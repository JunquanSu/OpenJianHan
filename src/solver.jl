# Continuation stores states of P, with x derivatives. Public radial queries
# convert these states to R and r derivatives only at the final evaluation.
struct TaylorPatch{T <: AbstractFloat}
    center::Complex{T}
    radius::T
    coefficients::Vector{Complex{T}}
end

struct WKBPatch{T <: AbstractFloat}
    expansion::WKBLocal{T}
    radius::T
    weights::NTuple{2, Complex{T}}
end

const Patch{T} = Union{TaylorPatch{T}, WKBPatch{T}}

center(p::TaylorPatch) = p.center
center(p::WKBPatch) = p.expansion.center

patch_value(mode, p::TaylorPatch, x) = series_value(p.coefficients, x - p.center)
patch_scalar(mode, p::TaylorPatch, x) = series_scalar(p.coefficients, x - p.center)

function patch_value(mode, p::WKBPatch, x; terms = length(p.expansion.corrections))
    a = wkb_basis(p.expansion, x, 1; terms)
    b = wkb_basis(p.expansion, x, -1; terms)
    normal_to_p(mode, x, combine_states(a, b, p.weights[1], p.weights[2]))
end

function patch_scalar(mode, p::WKBPatch, x)
    a = wkb_basis_scalar(p.expansion, x, 1)
    b = wkb_basis_scalar(p.expansion, x, -1)
    normal_to_p_scalar(mode, x, p.weights[1] * a + p.weights[2] * b)
end

physical_patch_value(mode, p::TaylorPatch, x) = to_radial(mode, x, patch_value(mode, p, x))

function physical_patch_value(mode, p::TaylorPatch, x::Real)
    if iszero(imag(p.center))
        return to_radial(mode, x, series_value(p.coefficients, x - real(p.center)))
    end
    to_radial(mode, complex(x), patch_value(mode, p, complex(x)))
end

function physical_patch_value(mode, p::WKBPatch, x)
    normal_to_radial(mode, x, wkb_weighted(p.expansion, x, p.weights))
end

struct RealPatchIndex{T}
    boundaries::Vector{T}
    at_boundary::Vector{Int}
    between_boundaries::Vector{Int}
end

# Preserve the original "first covering patch" rule, but find it in O(log n).
# Complex paths retain the general disc search. Expand interval endpoints by
# one ulp and recheck the selected disc, so rounding cannot exclude a valid hit.
function real_patch_index(path::Vector{Patch{T}}) where {T}
    empty_index = RealPatchIndex{T}(T[], Int[], Int[])
    T === Float64 || return empty_index
    any(p -> !iszero(imag(center(p))), path) && return empty_index
    events = Tuple{T, Int, Bool}[]
    for (j, p) in enumerate(path)
        c = real(center(p))
        push!(events, (prevfloat(c - p.radius), j, true), (nextfloat(c + p.radius), j, false))
    end
    sort!(events; by = first)
    active = BitSet()
    bounds = T[]
    points = Int[]
    intervals = Int[]
    j = 1
    while j <= length(events)
        k = j
        while k < length(events) && events[k + 1][1] == events[j][1]
            k += 1
        end
        for n = j:k
            events[n][3] && push!(active, events[n][2])
        end
        push!(bounds, events[j][1])
        push!(points, isempty(active) ? 0 : first(active))
        for n = j:k
            !events[n][3] && delete!(active, events[n][2])
        end
        push!(intervals, isempty(active) ? 0 : first(active))
        j = k + 1
    end
    RealPatchIndex{T}(bounds, points, intervals)
end

@inline function indexed_patch(index::RealPatchIndex, x)
    k = searchsortedlast(index.boundaries, x)
    k == 0 && return 0
    x == index.boundaries[k] ? index.at_boundary[k] : index.between_boundaries[k]
end

"""Solve `y = c₁*a + c₂*b` using the value and first derivative of each state."""
function match_two_states(a, b, y)
    det = a[1] * b[2] - a[2] * b[1]
    isfinite(det) && !iszero(det) || throw(ConvergenceError("singular matching basis"))
    ((y[1] * b[2] - y[2] * b[1]) / det, (a[1] * y[2] - a[2] * y[1]) / det)
end

function p_residual(p, x, state)
    b, c = p_equation(p)
    y, d, d2 = state
    terms = (x * (1 - x) * d2, evalpoly(x, b) * d, evalpoly(x, c) * y)
    abs(sum(terms)) / max(maximum(abs.(terms)), floatmin(typeof(real(x))))
end

function cr_probe(p, x, h)
    mid = x + h / 2
    # Stay off the propagation line, but do not move many e-folding lengths
    # in its imaginary direction at very high frequency.
    offset = min(abs(h) / 16, inv(1 + abs(p.epsilon * p.kappa) + abs(p.tau) / abs(mid)))
    mid + im * (h / abs(h)) * offset
end

"""
Continue a P state from x0 to target through overlapping accepted local patches.

WKB is a candidate acceleration: it must agree with a lower-order expansion,
satisfy independent ODE residual checks, and pass CR before acceptance. Taylor
continuation is the fallback and also requires a truncation estimate and CR.
Failure to resolve a valid step raises `ConvergenceError`.
"""
function continue_path(
    p::TeukolskyMode{T},
    x0,
    state,
    target;
    tol = T(1e-13),
    order = 40,
    high_frequency = true,
    max_steps = 20000,
    cr_tol = nothing,
    wkb_data = nothing,
) where {T}
    x = Complex{T}(x0)
    target = Complex{T}(target)
    y, d = Complex{T}.(state[1:2])
    patches = Patch{T}[]
    accepted_wkb = 0
    cr_max = zero(T)
    cr_count = 0
    cr_ratio = zero(T)
    use_wkb = high_frequency && abs(p.omega) >= 5
    normal_data = use_wkb && isnothing(wkb_data) ? WKBModeData(p) : wkb_data
    for _ = 1:max_steps
        abs(target - x) <= 8eps(T) * max(one(T), abs(target)) && return (
            patches,
            (y, d),
            accepted_wkb,
            (checks = cr_count, max_residual = cr_max, max_acceptance_ratio = cr_ratio),
        )
        h =
            (target - x) / abs(target - x) *
            min(abs(target - x), T(0.4) * min(abs(x), abs(1 - x)))
        patch = nothing
        candidate = nothing
        if use_wkb && abs(sqrt(normal_potential(normal_data, x)) * h) > 8
            w = wkb_local(p, x, normal_data; order = 12, degree = 40)
            h = (target - x) / abs(target - x) * min(abs(h), w.radius)
            a = normal_to_p(p, x, wkb_basis(w, x, 1))
            b = normal_to_p(p, x, wkb_basis(w, x, -1))
            weights = match_two_states(a, b, (y, d))
            wp = WKBPatch(w, T(abs(h)), weights)
            trial = patch_value(p, wp, x + h)
            lower = patch_value(p, wp, x + h; terms = length(w.corrections) - 2)
            err = relative_difference(trial, lower)
            if isfinite(err) &&
               err < tol &&
               p_residual(p, x + h, trial) < 10tol &&
               p_residual(p, x + h / 2, patch_value(p, wp, x + h / 2)) < 10tol
                z = cr_probe(p, x, h)
                cr = check_local_analyticity(
                    p,
                    t -> patch_value(p, wp, t),
                    z,
                    patch_value(p, wp, z),
                    abs(h) / 4;
                    tol = cr_tol,
                    scalar = t -> patch_scalar(p, wp, t),
                )
                if cr.passed
                    patch = wp
                    candidate = trial
                    accepted_wkb += 1
                    cr_count += 1
                    cr_max = max(cr_max, cr.residual)
                    cr_ratio = max(cr_ratio, cr.acceptance_ratio)
                end
            end
        end
        if isnothing(patch)
            coeff = ordinary_series(p, x, y, d; order)
            for retry = 1:100
                trial = series_value(coeff, h)
                scale = max(abs(trial[1]), abs(h * trial[2]), abs(y), eps(T) * abs(d))
                # A generator would capture h, which is reassigned on retries,
                # boxing every subsequent step calculation in Julia's lowering.
                tail = zero(T)
                @inbounds for n = (order - 3):order
                    tail += abs(coeff[n + 1] * h ^ n) * max(1, n)
                end
                if isfinite(tail) && tail <= tol * scale && all(isfinite, trial)
                    tp = TaylorPatch(x, T(abs(h)), coeff)
                    z = cr_probe(p, x, h)
                    cr = check_local_analyticity(
                        p,
                        t -> patch_value(p, tp, t),
                        z,
                        patch_value(p, tp, z),
                        abs(h) / 4;
                        tol = cr_tol,
                        scalar = t -> patch_scalar(p, tp, t),
                    )
                    if cr.passed
                        patch = tp
                        candidate = trial
                        cr_count += 1
                        cr_max = max(cr_max, cr.residual)
                        cr_ratio = max(cr_ratio, cr.acceptance_ratio)
                        break
                    end
                end
                h /= 2
                abs(h) > eps(T) * max(abs(x), one(T)) ||
                    throw(ConvergenceError("Taylor continuation step underflow at x=$x"))
            end
            isnothing(patch) && throw(ConvergenceError("Taylor step could not meet tolerance"))
        end
        push!(patches, patch)
        x += h
        y, d = candidate[1:2]
    end
    throw(ConvergenceError("continuation exceeded $max_steps patches"))
end

"""
Reusable homogeneous radial solution and its validation metadata.

Every four-entry basis collection is ordered `(Hin, Hout, Iin, Iout)`. The
physical solutions are Rin = Hin and Rup = Iout before optional normalization.
Connection coefficients express Hin in the infinity basis, then Iout in the
horizon basis. Cached paths and indices are read-only during evaluation.
"""
struct RadialSolution{T <: AbstractFloat, I}
    # Mode and boundary representations.
    mode::TeukolskyMode{T}
    horizon::NTuple{2, LocalSeries{T}}
    infinity::NTuple{2, I}
    # Accepted continuation, initial anchors, and matching data.
    paths::NTuple{4, Vector{Patch{T}}}
    seeds::NTuple{4, Tuple{Complex{T}, NTuple{3, Complex{T}}}}
    match::T
    connection::NTuple{4, Complex{T}}
    connection_point::Complex{T}
    connection_states::NTuple{4, NTuple{2, Complex{T}}}
    # Construction settings and mandatory analyticity diagnostics.
    tolerance::T
    order::Int
    high_frequency::Bool
    wkb_patches::Int
    infinity_method::Symbol
    cr_checks::Int
    cr_max_residual::T
    cr_tolerance::T
    cr_max_acceptance_ratio::T
    # Optional real-axis interval lookup; complex paths use the disc search.
    real_indices::NTuple{4, RealPatchIndex{T}}
end

"""
    solve_radial(s,l,m,a,omega; kwargs...)
    solve_radial(mode; tol=1e-13, match_x=-1, infinity=:auto, high_frequency=true)

Construct both homogeneous solutions and all scattering amplitudes. The four local
bases have leading P coefficient one; use `normalization=:unit` to obtain unit
transmission for the physical radial solutions. `infinity=:auto` uses the
residual-checked inverse-power expansion for real Float64 frequencies, including
low frequency. For complex frequencies and higher precision it selects the
confluent hypergeometric expansion below |omega|=0.01; `infinity=:hypergeometric`
requests that independent method explicitly.

Construction initializes `(Hin, Hout, Iin, Iout)`, continues them to `match_x`,
matches the bases, and extends the physical solutions across the overlap.
All accepted seeds and continuation patches undergo CR checks. Repeated
`radial` queries reuse the saved expansions.
"""
solve_radial(s, l, m, a, ω; lambda = nothing, kwargs...) =
    solve_radial(TeukolskyMode(s, l, m, a, ω; lambda); kwargs...)

function solve_radial(
    p::TeukolskyMode{T};
    tol = T(1e-13),
    match_x = nothing,
    order = 40,
    infinity = :auto,
    high_frequency = true,
    max_steps = 20000,
    low_frequency_bits = 192,
    low_frequency_order = 40,
    low_frequency_tolerance = nothing,
    infinity_max_order = nothing,
    cr_tol = nothing,
    guard = :auto,
) where {T}
    tol = T(tol)
    xm = T(isnothing(match_x) ? (lateral_frequency(p.omega) ? -0.5 : -1) : match_x)
    0 < tol < 1 || throw(ArgumentError("tol must lie in (0,1)"))
    tol >= 10eps(T) ||
        throw(ArgumentError("tol is below working precision; use BigFloat inputs"))
    isfinite(xm) && xm < 0 || throw(DomainError(xm, "match_x must be finite and negative"))
    order >= 12 || throw(ArgumentError("order must be at least 12"))
    guard in (:auto, :off) || throw(ArgumentError("guard must be :auto or :off"))
    if guard == :auto && T === Float64 && lateral_frequency(p.omega)
        return guarded_radial(
            p;
            tol,
            match_x = xm,
            order,
            infinity,
            high_frequency,
            max_steps,
            low_frequency_bits,
            low_frequency_order,
            low_frequency_tolerance,
            infinity_max_order,
            cr_tol,
        )
    end
    infinity in (:auto, :asymptotic, :hypergeometric) ||
        throw(ArgumentError("invalid infinity method"))
    method =
        infinity == :auto ?
        (
            (T !== Float64 || !iszero(imag(p.omega))) && abs(p.omega) < T(0.01) ?
            :hypergeometric : :asymptotic
        ) : infinity
    localtol = max(tol / 100, 10eps(T))
    crtol = isnothing(cr_tol) ? 500eps(T) ^ (T(4) / 5) : T(cr_tol)
    crtol > 0 || throw(ArgumentError("cr_tol must be positive"))
    h = if lateral_frequency(p.omega)
        # Start from a converged analytic germ inside its unit disc. Starting
        # much closer to the horizon amplifies a spurious Frobenius branch on
        # the lower bank, even when every local ODE and CR check passes.
        (
            lateral_horizon_series(p, :in; tol = localtol),
            lateral_horizon_series(p, :out; tol = localtol),
        )
    else
        (
            horizon_series(p, :in; order, tol = localtol),
            horizon_series(p, :out; order, tol = localtol),
        )
    end
    infinity_order =
        isnothing(infinity_max_order) ?
        (lateral_frequency(p.omega) && abs(imag(p.omega)) > 40 ? 512 : 180) : infinity_max_order
    ii =
        method == :hypergeometric ?
        low_frequency_pair(
            p;
            bits = low_frequency_bits,
            N = low_frequency_order,
            cf_tol = low_frequency_tolerance,
        ) :
        (
            infinity_series(p, :in; tol = localtol, max_order = infinity_order),
            infinity_series(p, :out; tol = localtol, max_order = infinity_order),
        )
    patches = Vector{Patch{T}}[]
    seeds = Tuple{Complex{T}, NTuple{3, Complex{T}}}[]
    states = NTuple{2, Complex{T}}[]
    nwkb = 0
    cr_count = 0
    cr_max = zero(T)
    cr_ratio = zero(T)
    wkb_data = high_frequency && abs(p.omega) >= 5 ? WKBModeData(p) : nothing
    for j = 1:4
        localbasis = j <= 2 ? h[j] : ii[j - 2]
        # Start the low-frequency infinity bases in the wave zone and propagate
        # inward. Propagating the decaying outgoing near-zone solution outward
        # amplifies tiny admixtures of the growing independent solution.
        start =
            j <= 2 ? -h[j].radius :
            method == :hypergeometric ? -max(T(8), T(p.l + 1) / (p.kappa * abs(p.omega))) :
            -ii[j - 2].radius
        # Complex-ray initialization keeps infinity waves oscillatory. Continue in
        # the same analytic sector to the real exterior. Real frequencies stay real.
        # The upper-half-plane outgoing wave has an unambiguous decaying
        # real-axis germ. Keeping its path real also gives stable cached queries.
        stable_real_outgoing = j == 4 && imag(p.omega) > 0 && lateral_frequency(p.omega)
        if j > 2 && method == :asymptotic && !iszero(imag(p.omega)) && !stable_real_outgoing
            if lateral_frequency(p.omega)
                start = balanced_infinity_seed(p, abs(start))
            else
                angle = atan(imag(p.omega), abs(real(p.omega)))
                start = Complex{T}(start) * exp(-im * sign(real(p.omega)) * angle)
            end
        end
        x0 = Complex{T}(start)
        initial = Tuple(Complex{T}.(series_value(localbasis, x0)))
        all(isfinite, initial) && maximum(abs, initial) > 0 ||
            throw(ConvergenceError("boundary seed overflow or underflow; use higher precision"))
        cr = check_local_analyticity(
            p,
            z -> series_value(localbasis, z),
            x0,
            initial,
            boundary_neighborhood(localbasis, x0);
            tol = crtol,
            scalar = z -> series_scalar(localbasis, z),
        )
        # A truncated boundary polynomial may be ill-conditioned even when its
        # ODE residual is small. Move deeper into its valid asymptotic domain
        # until the *independent* analyticity/derivative check also passes.
        for _ = 1:24
            cr.passed && break
            x0 *= j <= 2 ? T(0.8) : T(1.2)
            initial = Tuple(Complex{T}.(series_value(localbasis, x0)))
            cr = check_local_analyticity(
                p,
                z -> series_value(localbasis, z),
                x0,
                initial,
                boundary_neighborhood(localbasis, x0);
                tol = crtol,
                scalar = z -> series_scalar(localbasis, z),
            )
        end
        cr.passed ||
            throw(ConvergenceError("boundary basis $j failed Cauchy–Riemann check at $x0"))
        cr_count += 1
        cr_max = max(cr_max, T(cr.residual))
        cr_ratio = max(cr_ratio, T(cr.acceptance_ratio))
        # The horizon high-frequency expansion is checked against Frobenius
        # before it may replace its seed.
        if j <= 2 && high_frequency && abs(p.omega) >= 5
            w = wkb_horizon(p, j == 1 ? :in : :out)
            trial = horizon_wkb_value(p, w, x0)
            if relative_difference(initial, trial) < localtol
                cr = check_local_analyticity(
                    p,
                    z -> horizon_wkb_value(p, w, z),
                    x0,
                    trial,
                    abs(x0) / 2;
                    tol = crtol,
                )
                if cr.passed
                    initial = Tuple(Complex{T}.(trial))
                    cr_count += 1
                    cr_max = max(cr_max, T(cr.residual))
                    cr_ratio = max(cr_ratio, T(cr.acceptance_ratio))
                end
            end
        end
        path, st, nw, cr =
            if j <= 2 && lateral_frequency(p.omega) && abs(xm) <= localbasis.radius
                value = Tuple(Complex{T}.(series_value(localbasis, complex(xm))))
                check = check_local_analyticity(
                    p,
                    z -> series_value(localbasis, z),
                    complex(xm),
                    value,
                    boundary_neighborhood(localbasis, complex(xm));
                    tol = crtol,
                    scalar = z -> series_scalar(localbasis, z),
                )
                check.passed || throw(ConvergenceError("matching horizon germ failed CR check"))
                (
                    Patch{T}[],
                    (value[1], value[2]),
                    0,
                    (
                        checks = 1,
                        max_residual = T(check.residual),
                        max_acceptance_ratio = T(check.acceptance_ratio),
                    ),
                )
            else
                continue_path(
                    p,
                    x0,
                    initial,
                    xm;
                    tol = localtol,
                    order,
                    high_frequency,
                    max_steps,
                    cr_tol = crtol,
                    wkb_data,
                )
            end
        push!(patches, path)
        push!(seeds, (x0, initial))
        push!(states, st)
        nwkb += nw
        cr_count += cr.checks
        cr_max = max(cr_max, cr.max_residual)
        cr_ratio = max(cr_ratio, cr.max_acceptance_ratio)
    end
    connection_point = complex(xm)
    matched_states = Tuple(states)
    if lateral_frequency(p.omega) && imag(p.omega) < -40
        # A real overlap can make a tiny reflected amplitude a difference of
        # nearly parallel states. Move only the connection calculation into
        # the same bank's complex overlap; physical query paths stay unchanged.
        try
            connection_point, matched_states, extra_cr = lateral_connection_states(
                p,
                h,
                ii,
                seeds;
                tol = localtol,
                order,
                cr_tol = crtol,
                max_steps,
            )
            cr_count += extra_cr.checks
            cr_max = max(cr_max, extra_cr.max_residual)
            cr_ratio = max(cr_ratio, extra_cr.max_acceptance_ratio)
        catch exception
            exception isa ConvergenceError || rethrow()
            @debug "Complex overlap unavailable; retain independently checked real overlap" exception
        end
    end
    hin, hout, iin, iout = matched_states
    I(a, b) = a[1] * b[2] - a[2] * b[1]
    factor = iota(p, connection_point)
    # x<0, d/dx log(-x)=1/x: both printed constants (48–49) need a minus sign.
    Wh = -(p.s + im * (p.epsilon + p.tau))
    Wi = -2im * p.epsilon * p.kappa
    co = (
        factor * I(hin, iout) / Wi,
        -factor * I(hin, iin) / Wi,
        factor * I(iout, hout) / Wh,
        -factor * I(iout, hin) / Wh,
    )
    all(isfinite, co) || throw(ConvergenceError("nonfinite connection coefficients"))
    # Cache the physical solutions across the overlap. At low frequency the two
    # infinity bases almost cancel; evaluating their linear combination there
    # would destroy otherwise accurate boundary data.
    far =
        method == :hypergeometric ? -max(T(8), T(p.l + 1) / (p.kappa * abs(p.omega))) :
        min(real(seeds[3][1]), real(seeds[4][1]), xm)
    near = max(real(seeds[1][1]), real(seeds[2][1]), xm)
    for (j, destination) in ((1, far), (4, near))
        ext, _, nw, cr = continue_path(
            p,
            xm,
            states[j],
            destination;
            tol = localtol,
            order,
            high_frequency,
            max_steps,
            cr_tol = crtol,
            wkb_data,
        )
        append!(patches[j], ext)
        nwkb += nw
        cr_count += cr.checks
        cr_max = max(cr_max, cr.max_residual)
        cr_ratio = max(cr_ratio, cr.max_acceptance_ratio)
    end
    RadialSolution{T, typeof(ii[1])}(
        p,
        h,
        ii,
        Tuple(patches),
        Tuple(seeds),
        xm,
        co,
        connection_point,
        matched_states,
        tol,
        order,
        high_frequency,
        nwkb,
        method,
        cr_count,
        cr_max,
        crtol,
        cr_ratio,
        Tuple(real_patch_index(path) for path in patches),
    )
end

"""Evaluate one of the four P bases; uncached points use CR-checked continuation."""
function basis_value(sol::RadialSolution{T}, j::Int, x)::NTuple{3, Complex{T}} where {T}
    x = Complex{T}(x)
    loc = j <= 2 ? sol.horizon[j] : sol.infinity[j - 2]
    if j <= 2 && abs(x) <= loc.radius
        return series_value(loc, x)
    elseif j > 2 && sol.infinity_method == :asymptotic && abs(x) >= loc.radius
        return series_value(loc, x)
    end
    path = sol.paths[j]
    for patch in path
        abs(x - center(patch)) <= patch.radius * (1 + 8eps(T)) &&
            return patch_value(sol.mode, patch, x)
    end
    # Outside cached discs (e.g. real queries beside a complex continuation ray):
    # continue from the nearest valid anchor without modifying the shared solution.
    seed, state = sol.seeds[j]
    distance = abs(seed - x)
    for patch in path
        if abs(center(patch) - x) < distance
            seed = center(patch)
            state = patch_value(sol.mode, patch, seed)
            distance = abs(seed - x)
        end
    end
    newpath, _st, _, _ = continue_path(
        sol.mode,
        seed,
        state,
        x;
        tol = max(sol.tolerance / 100, 10eps(T)),
        order = sol.order,
        high_frequency = sol.high_frequency,
        cr_tol = sol.cr_tolerance,
    )
    isempty(newpath) ? state : patch_value(sol.mode, last(newpath), x)
end

"""Summary of all mandatory CR checks performed while constructing this solution."""
analyticity_report(sol::RadialSolution) = (
    checks = sol.cr_checks,
    max_residual = sol.cr_max_residual,
    tolerance = sol.cr_tolerance,
    max_acceptance_ratio = sol.cr_max_acceptance_ratio,
    method = :independent_real_imaginary_richardson_stencils,
)

function p_solution(
    sol::RadialSolution{T},
    branch,
    x;
    search_cache = true,
)::NTuple{3, Complex{T}} where {T}
    ci, co, hi, ho = sol.connection
    if branch == :in
        if search_cache
            for patch in sol.paths[1]
                abs(x - center(patch)) <= patch.radius &&
                    return patch_value(sol.mode, patch, complex(x))
            end
        end
        x >= sol.match && return basis_value(sol, 1, x)
        a = basis_value(sol, 3, x)
        b = basis_value(sol, 4, x)
        result = combine_states(a, b, ci, co)
        abs(ci * a[1]) + abs(co * b[1]) > 50abs(result[1]) && return basis_value(sol, 1, x)
        return result
    elseif branch == :up
        if search_cache
            for patch in sol.paths[4]
                abs(x - center(patch)) <= patch.radius &&
                    return patch_value(sol.mode, patch, complex(x))
            end
        end
        x <= sol.match && return basis_value(sol, 4, x)
        a = basis_value(sol, 1, x)
        b = basis_value(sol, 2, x)
        result = combine_states(a, b, hi, ho)
        abs(hi * a[1]) + abs(ho * b[1]) > 50abs(result[1]) && return basis_value(sol, 4, x)
        return result
    end
    throw(ArgumentError("radial branch must be :in or :up"))
end

"""
    radial(solution, branch, r; normalization=:paper)

Return `(R, dR/dr, d²R/dr²)` from the differentiated local expansion.
`branch=:in` selects the solution incoming at the horizon; `branch=:up` selects
the solution outgoing at infinity. Use `normalization=:unit` to set the
corresponding physical transmission amplitude to one.
"""
function radial(
    sol::RadialSolution{T},
    branch::Symbol,
    r::Real;
    normalization = :paper,
) where {T}
    r = T(r)
    rp = 1 + sol.mode.kappa
    isfinite(r) && r > rp ||
        throw(DomainError(r, "radial evaluation requires finite r > rplus"))
    normalization in (:paper, :unit) ||
        throw(ArgumentError("normalization must be :paper or :unit"))
    x = xcoordinate(sol.mode, r)
    state = physical_state(sol, branch, x)
    if normalization == :unit
        factors = normalization_factors(sol.mode)
        f = branch == :in ? factors[1] : factors[4]
        return state ./ f
    end
    state
end

# Prefer direct physical boundary evaluation and cached patches. A cancellation
# guard returns to the independently continued physical solution when matching
# coefficients would combine two much larger, nearly opposite basis values.
function physical_state(sol::RadialSolution{T}, branch, x)::NTuple{3, Complex{T}} where {T}
    branch in (:in, :up) || throw(ArgumentError("radial branch must be :in or :up"))
    if branch == :up &&
       imag(sol.mode.omega) > 0 &&
       lateral_frequency(sol.mode.omega) &&
       isnothing(covering_physical_patch(sol, 4, x))
        return lateral_upgoing_state(sol, x)
    end
    if lateral_frequency(sol.mode.omega)
        # Boundary-defined states remain authoritative near a Stokes line.
        # A matched combination of nearly parallel auxiliary bases can satisfy
        # the ODE and CR while losing the requested boundary normalization.
        return to_radial(sol.mode, complex(x), basis_value(sol, branch == :in ? 1 : 4, x))
    end
    j = branch == :in ? 1 : 4
    if T === Float64 && sol.infinity_method == :asymptotic && x <= sol.match
        ii, oo = sol.infinity
        if branch == :up && -x >= oo.radius
            return physical_infinity_value(sol.mode, oo, x, :out)
        elseif branch == :in && -x >= max(ii.radius, oo.radius)
            a = physical_infinity_value(sol.mode, ii, x, :in)
            b = physical_infinity_value(sol.mode, oo, x, :out)
            ci, co = sol.connection[1:2]
            result = combine_states(a, b, ci, co)
            abs(ci * a[1]) + abs(co * b[1]) <= 50abs(result[1]) && return result
        end
    end
    index = sol.real_indices[j]
    if !isempty(index.boundaries)
        k = indexed_patch(index, x)
        if k > 0
            patch = sol.paths[j][k]
            abs(x - center(patch)) <= patch.radius &&
                return physical_patch_value(sol.mode, patch, x)
            # Only a rounded endpoint can reach this fallback.
            return to_radial(sol.mode, complex(x), p_solution(sol, branch, x))
        end
        return to_radial(sol.mode, complex(x), p_solution(sol, branch, x; search_cache = false))
    end
    for patch in sol.paths[j]
        abs(x - center(patch)) <= patch.radius &&
            return physical_patch_value(sol.mode, patch, x)
    end
    to_radial(sol.mode, complex(x), p_solution(sol, branch, x))
end

(sol::RadialSolution)(branch::Symbol, r::Real; kwargs...) = radial(sol, branch, r; kwargs...)

function radial(sol::RadialSolution, branch::Symbol, rs::AbstractArray; kwargs...)
    map(r -> radial(sol, branch, r; kwargs...), rs)
end

"""
    radial!(out, solution, radii; normalization=:paper)

Write both physical solutions into a preallocated 6×length(radii) complex matrix.
Rows are `(Rin, Rin_r, Rin_rr, Rup, Rup_r, Rup_rr)`, matching the native interface.
Radii may be unsorted; `normalization=:unit` sets each transmission amplitude to
one. Output and radii must have one-based indices and must not share storage.
The caller must also allocate output independently of the solution's internal
coefficient arrays; that internal-storage aliasing is not checked.

Each column uses the same accepted expansions as `radial`. Cached solutions of
the same kind share their physical transformation at that radius. Dimensions
and normalization are checked before writing; if evaluation later fails, earlier
columns may already have been written. The function returns `out`.
"""
function radial!(
    out::AbstractMatrix{Complex{T}},
    sol::RadialSolution{T},
    radii::AbstractVector{<:Real};
    normalization = :paper,
) where {T}
    Base.require_one_based_indexing(out, radii)
    size(out) == (6, length(radii)) ||
        throw(DimensionMismatch("radial! output must have size (6, length(radii))"))
    Base.mightalias(out, radii) &&
        throw(ArgumentError("radial! output and radii must not share storage"))
    normalization in (:paper, :unit) ||
        throw(ArgumentError("normalization must be :paper or :unit"))
    unit = normalization == :unit
    factors = unit ? normalization_factors(sol.mode) : nothing
    rp = 1 + sol.mode.kappa
    for (column, radius) in enumerate(radii)
        r = T(radius)
        isfinite(r) && r > rp ||
            throw(DomainError(r, "radial evaluation requires finite r > rplus"))
        incoming, outgoing = physical_state_pair(sol, xcoordinate(sol.mode, r))
        if unit
            incoming = incoming ./ factors[1]
            outgoing = outgoing ./ factors[4]
        end
        @inbounds for derivative = 1:3
            out[derivative, column] = incoming[derivative]
            out[derivative + 3, column] = outgoing[derivative]
        end
    end
    out
end

# Return the same first covering patch used by scalar evaluation. An empty
# real-axis index denotes a complex path and requires the ordinary disc search.
function covering_physical_patch(sol, j, x)
    path = sol.paths[j]
    index = sol.real_indices[j]
    if !isempty(index.boundaries)
        k = indexed_patch(index, x)
        k == 0 && return nothing
        patch = path[k]
        return abs(x - center(patch)) <= patch.radius ? patch : nothing
    end
    for patch in path
        abs(x - center(patch)) <= patch.radius && return patch
    end
    nothing
end

function physical_state_pair(sol::RadialSolution{T}, x) where {T}
    if lateral_frequency(sol.mode.omega)
        return physical_state(sol, :in, x), physical_state(sol, :up, x)
    end
    # Preserve the scalar boundary-first choice, including query truncation
    # and its guard-precision phase evaluation.
    boundary =
        T === Float64 &&
        sol.infinity_method == :asymptotic &&
        x <= sol.match &&
        -x >= sol.infinity[2].radius
    if !boundary
        incoming = covering_physical_patch(sol, 1, x)
        outgoing = covering_physical_patch(sol, 4, x)
        if incoming isa TaylorPatch &&
           outgoing isa TaylorPatch &&
           iszero(imag(incoming.center)) &&
           iszero(imag(outgoing.center))
            transform = transformation(sol.mode, x)
            a = series_value(incoming.coefficients, x - real(incoming.center))
            b = series_value(outgoing.coefficients, x - real(outgoing.center))
            return (
                transformed_radial_state(sol.mode, a, transform),
                transformed_radial_state(sol.mode, b, transform),
            )
        elseif incoming isa WKBPatch && outgoing isa WKBPatch
            transform = normal_radial_transformation(sol.mode, x)
            a = wkb_weighted(incoming.expansion, x, incoming.weights)
            b = wkb_weighted(outgoing.expansion, x, outgoing.weights)
            return (
                transformed_radial_state(sol.mode, a, transform),
                transformed_radial_state(sol.mode, b, transform),
            )
        end
    end
    physical_state(sol, :in, x), physical_state(sol, :up, x)
end

"""Derivatives through arbitrary nonnegative order; orders >=3 use Appendix C."""
function radial_derivatives(sol, branch, r, N::Integer = 2; normalization = :paper)
    N >= 0 || throw(ArgumentError("derivative order must be nonnegative"))
    st = radial(sol, branch, r; normalization)
    N <= 2 && return collect(st[1:(N + 1)])
    A, B, C = radial_polynomials(sol.mode)
    derivative_values(ode_series(pshift(A, r), pshift(B, r), pshift(C, r), st[1], st[2], N))
end

"""Coefficients expressing Hin in `(Iin, Iout)` and Iout in `(Hin, Hout)`."""
connection_coefficients(sol::RadialSolution) = (
    infinity_in = sol.connection[1],
    infinity_out = sol.connection[2],
    horizon_in = sol.connection[3],
    horizon_out = sol.connection[4],
)
"""
Return the six physical scattering amplitudes `(Binc, Bref, Btrans, Cinc, Cref,
Ctrans)`. `normalization=:unit` divides each solution's amplitudes by its
transmission amplitude. Very small reflection coefficients can be limited by
cancellation in matching even when the radial states are accurate.
"""
function amplitudes(sol::RadialSolution; normalization = :paper)
    normalization in (:paper, :unit) || throw(ArgumentError("invalid normalization"))
    h1, h2, i1, i2 = normalization_factors(sol.mode)
    c = sol.connection
    Bin = c[1] * i1
    Bref = c[2] * i2
    Btrans = h1
    Cref = c[3] * h1
    Cinc = c[4] * h2
    Ctrans = i2
    if normalization == :unit
        Bin /= Btrans
        Bref /= Btrans
        Cref /= Ctrans
        Cinc /= Ctrans
        Btrans = one(Btrans)
        Ctrans = one(Ctrans)
    end
    (; Binc = Bin, Bref, Btrans, Cinc, Cref, Ctrans)
end
