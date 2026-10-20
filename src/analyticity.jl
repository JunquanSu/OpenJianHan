"""
    cauchy_riemann_check(f, z; radius, derivative=nothing, tol=nothing)

Check holomorphy numerically on an open complex neighbourhood. Independent
Richardson-extrapolated five-point real- and imaginary-direction stencils estimate ∂f/∂Re(z) and
∂f/∂Im(z). Tests u_x=v_y, u_y=-v_x and, when supplied, agreement with the
analytical complex derivative. The stencil never leaves `radius`.

`f` must return a complex scalar and accept genuinely complex arguments.
This is a necessary local numerical check, not a proof of global analyticity.
"""
function cauchy_riemann_check(f, z; radius, derivative = nothing, tol = nothing)
    T = typeof(float(real(z)))
    z = Complex{T}(z)
    radius = T(radius)
    isfinite(radius) && radius > 0 ||
        throw(ArgumentError("CR neighbourhood radius must be positive and finite"))
    tolerance = isnothing(tol) ? 500eps(T) ^ (T(4) / 5) : T(tol)
    tolerance > 0 || throw(ArgumentError("CR tolerance must be positive"))
    f0 = f(z)
    scale = radius
    if !isnothing(derivative) && abs(derivative) > 0 && abs(f0) > 0
        scale = min(scale, abs(f0 / derivative))
    end
    # Extrapolating the fourth-order stencil gives sixth-order truncation and
    # permits larger displacements. This matters for exp(i*large*log(z)), whose
    # phase evaluation has more roundoff than a single arithmetic operation.
    unrounded_step = min(radius / 8, eps(T) ^ (T(1) / 7) * scale)
    # Make +/-h, +/-2h and +/-h/2 representable offsets of both coordinates.
    # Otherwise subtractive rounding in z+h masquerades as a CR violation when
    # a large phase forces h to be very small compared with |z|.
    spacing = max(eps(real(z)), eps(imag(z)))
    # Assign h only once before capturing it in stencil. Reassigning a captured
    # local causes Julia to box it, adding allocations to every continuation step.
    h = 4spacing * round(unrounded_step / (4spacing))
    h > 8eps(T) * max(abs(z), floatmin(T)) || throw(
        ConvergenceError("Cauchy–Riemann stencil cannot resolve the neighbourhood at z=$z"),
    )
    # Difference first, then multiply: constants cancel before large factors act.
    function stencil(direction)
        fp = f(z + direction * h)
        fm = f(z - direction * h)
        fpp = f(z + 2direction * h)
        fmm = f(z - 2direction * h)
        fph = f(z + direction * h / 2)
        fmh = f(z - direction * h / 2)
        coarse = (8 * (fp - fm) - (fpp - fmm)) / (12h)
        fine = (8 * (fph - fmh) - (fp - fm)) / (6h)
        ((16fine - coarse) / 15, maximum(abs.((fp, fm, fpp, fmm, fph, fmh, f0))))
    end
    dx, scale_x = stencil(one(z))
    dy, scale_y = stencil(im * one(z))
    cr = dx + im * dy
    magnitude =
        max(abs(dx), abs(dy), isnothing(derivative) ? zero(T) : abs(derivative), floatmin(T))
    # Cancellation in a finite-difference stencil has its own roundoff budget.
    # Report that budget separately from the requested relative tolerance.
    roundoff = 64eps(T) * max(scale_x, scale_y) / h
    mismatch =
        isnothing(derivative) ? zero(T) : max(abs(dx - derivative), abs(dy - im * derivative))
    passed =
        all(isfinite, (dx, dy, cr, mismatch)) &&
        abs(cr) <= tolerance * magnitude + roundoff &&
        mismatch <= tolerance * magnitude + roundoff
    (
        passed = passed,
        residual = abs(cr) / magnitude,
        ux_minus_vy = real(cr),
        uy_plus_vx = imag(cr),
        derivative_error = mismatch / magnitude,
        wirtinger = cr / 2,
        step = h,
        tolerance = tolerance,
        roundoff_bound = roundoff / magnitude,
        acceptance_ratio = max(abs(cr), mismatch) / (tolerance * magnitude + roundoff),
    )
end

function check_local_analyticity(p, f, x, state, radius; tol = nothing, scalar = nothing)
    # The principal log(-x) and log(1-x) are analytic in these discs; pole and
    # branch-point distances remain separate constraints from the CR test.
    bound = min(radius, abs(x), abs(1 - x)) / 4
    value = isnothing(scalar) ? z -> f(z)[1] : scalar
    cauchy_riemann_check(value, x; radius = bound, derivative = state[2], tol)
end
