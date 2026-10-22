"""
Normalized angular eigenmode; `A` and `lambda=A+c²-2mc` use Eqs. (95–96).

The angular coordinate is `x = cos(theta)`, distinct from the radial x coordinate.
`coefficients[j]` multiplies the normalized spherical basis with angular degree
`lmin + j - 1`.
"""
struct AngularMode{T <: AbstractFloat}
    s::Int
    l::Int
    m::Int
    c::Complex{T}
    A::Complex{T}
    lambda::Complex{T}
    coefficients::Vector{Complex{T}}
    lmin::Int
    error::T
end

function check_indices(s, l, m)
    l >= max(abs(s), abs(m)) || throw(ArgumentError("l must be >= max(|s|,|m|)"))
end

# Multiplication by x in the normalized Jacobi/spherical basis of Eq. (101).
function angular_matrix(s, m, c, L)
    T = typeof(real(c))
    j0 = max(abs(s), abs(m))
    n = L - j0 + 1
    diagonal = Vector{T}(undef, n + 1)
    offdiagonal = Vector{T}(undef, n)
    for (i, j) in enumerate(j0:(L + 1))
        diagonal[i] = j == 0 ? zero(T) : -T(m * s) / (j * (j + 1))
        if i <= n
            k = T(j + 1)
            offdiagonal[i] = sqrt((k * k - m * m) * (k * k - s * s) / (k * k * (4k * k - 1)))
        end
    end
    # X is tridiagonal: form its square's five diagonals directly. Include the
    # extra angular basis row through offdiagonal[n]^2 on the final diagonal.
    H = zeros(typeof(c), n, n)
    for (i, j) in enumerate(j0:L)
        d = diagonal[i]
        lower = i == 1 ? zero(T) : offdiagonal[i - 1] ^ 2
        H[i, i] =
            j * (j + 1) - s * (s + 1) + 2s * c * d -
            c * c * (d * d + lower + offdiagonal[i] ^ 2)
        if i < n
            H[i, i + 1] =
                H[i + 1, i] = offdiagonal[i] * (2s * c - c * c * (d + diagonal[i + 1]))
        end
        if i < n - 1
            H[i, i + 2] = H[i + 2, i] = -c * c * offdiagonal[i] * offdiagonal[i + 1]
        end
    end
    H
end

function angular_eigenpair(s, l, m, c, L)
    if typeof(real(c)) === Float64 && iszero(imag(c))
        # The real-frequency operator is real symmetric. Build that matrix
        # directly and let LAPACK overwrite its private storage, avoiding a
        # complex matrix, a real conversion, and a second eigensolver copy.
        H = angular_matrix(s, m, real(c), L)
        k = l - max(abs(s), abs(m)) + 1
        E = eigen!(Symmetric(H), k:k)
        v = complex.(E.vectors[:, 1])
        return complex(E.values[1]), normalize_angular_eigenvector(v)
    end
    H = angular_matrix(s, m, c, L)
    # Track the eigenvector continuously from c=0 (also for complex c).
    n = size(H, 1)
    v = zeros(ComplexF64, n)
    v[l - max(abs(s), abs(m)) + 1] = 1
    val = complex(Float64(l * (l + 1) - s * (s + 1)))
    if iszero(imag(c))
        # Sturm–Liouville eigenvalues retain their order on the real c axis.
        k = l - max(abs(s), abs(m)) + 1
        E = eigen(Symmetric(Float64.(real.(H))), k:k)
        v = complex.(E.vectors[:, 1])
        val = complex(E.values[1])
    else
        for t in range(0, 1; length = max(2, ceil(Int, 4abs(c)) + 1))[2:end]
            E = eigen(ComplexF64.(angular_matrix(s, m, c * t, L)))
            k = argmax(abs.(E.vectors' * v))
            v = E.vectors[:, k]
            val = E.values[k]
        end
    end
    T = typeof(real(c))
    v = Complex{T}.(v)
    λ = Complex{T}(val)
    if T != Float64
        # Newton correction of the eigenpair; avoids a Float64 accuracy ceiling.
        for _ = 1:12
            residual = H * v - λ * v
            maximum(abs.(residual)) < 64eps(T) * max(one(T), abs(λ)) && break
            J = [H - λ * I -v; transpose(conj(v)) zero(λ)]
            d = J \ vcat(-residual, zero(λ))
            v += d[1:n]
            λ += d[end]
            v /= norm(v)
        end
    end
    λ, normalize_angular_eigenvector(v)
end

function normalize_angular_eigenvector(v)
    v /= norm(v)
    k = argmax(abs.(v))
    v *= conj(v[k]) / abs(v[k])
    v
end

"""
    angular_mode(s,l,m,c; tol=..., max_degree=512)

Spectral angular solution with adaptive truncation and unit integral of |S|² on [-1,1].
`c=a*omega` may be complex. The mode is continued from its spherical value at c=0.
"""
function angular_mode(
    s::Integer,
    l::Integer,
    m::Integer,
    c::Number;
    tol = nothing,
    max_degree = 512,
)
    check_indices(s, l, m)
    T = typeof(float(real(c)))
    c = Complex{T}(c)
    isfinite(c) || throw(ArgumentError("c must be finite"))
    tol = isnothing(tol) ? max(T(2e-14), 100eps(T)) : T(tol)
    tol > 0 || throw(ArgumentError("tol must be positive"))
    L = max(l + 12, max(abs(s), abs(m)) + ceil(Int, 2abs(c)) + 12)
    old = nothing
    while L <= max_degree
        A, v = angular_eigenpair(s, l, m, c, L)
        tail = norm(v[max(1, end - 3):end])
        err = isnothing(old) ? T(Inf) : abs(A - old) / max(one(T), abs(A))
        if tail < tol && err < tol
            return AngularMode{T}(
                s,
                l,
                m,
                c,
                A,
                A + c * c - 2m * c,
                v,
                max(abs(s), abs(m)),
                max(tail, err),
            )
        end
        old = A
        L += 8
    end
    throw(
        ConvergenceError(
            "angular spectral truncation did not converge before degree $max_degree",
        ),
    )
end

separation_constant(s, l, m, c; kwargs...) = angular_mode(s, l, m, c; kwargs...).lambda

function jacobi(n, α, β, x)
    n < 0 && return zero(x)
    n == 0 && return one(x)
    p = one(x)
    q = ((α - β) + (α + β + 2) * x) / 2
    for k = 2:n
        t = 2k + α + β
        z =
            (
                (t - 1) * (t * (t - 2) * x + α ^ 2 - β ^ 2) * q -
                2 * (k + α - 1) * (k + β - 1) * t * p
            ) / (2k * (k + α + β) * (t - 2))
        p, q = q, z
    end
    q
end

"""
Evaluate the real Jacobi representation of a spin-weighted spherical mode.
The convention gives unit integral of its squared magnitude over x in [-1,1].
"""
function spherical(s::Integer, l::Integer, m::Integer, x::Real)
    check_indices(s, l, m)
    -1 <= x <= 1 || throw(DomainError(x, "angular x=cos(theta) must lie in [-1,1]"))
    T = typeof(float(x))
    α = abs(m + s)
    β = abs(m - s)
    n = l - max(abs(s), abs(m))
    # Log factorials avoid integer overflow; no special function dependency.
    lf(k) = sum(log(T(j)) for j = 1:k; init = zero(T))
    lognorm =
        (
            log(T(2n + α + β + 1)) - (α + β + 1) * log(T(2)) + lf(n + α + β) + lf(n) -
            lf(n + α) - lf(n + β)
        ) / 2
    exp(lognorm) * (1 - x) ^ (T(α) / 2) * (1 + x) ^ (T(β) / 2) * jacobi(n, α, β, T(x))
end

function spherical_pair(s, l, m, x)
    α = abs(m + s)
    β = abs(m - s)
    n = l - max(abs(s), abs(m))
    T = typeof(x)
    y = spherical(s, l, m, x)
    # Shifted Jacobi derivative is regular and avoids the erroneous printed (107).
    lf(k) = sum(log(T(j)) for j = 1:k; init = zero(T))
    norm = exp(
        (
            log(T(2n + α + β + 1)) - (α + β + 1) * log(T(2)) + lf(n + α + β) + lf(n) -
            lf(n + α) - lf(n + β)
        ) / 2,
    )
    dy =
        y * (-α / (2 * (1 - x)) + β / (2 * (1 + x))) +
        norm * (1 - x) ^ (T(α) / 2) * (1 + x) ^ (T(β) / 2) * (n + α + β + 1) / 2 *
        jacobi(n - 1, α + 1, β + 1, x)
    y, dy
end

"""Spherical expansion and absolute summand scales, before any precision guard."""
function angular_expansion_data(mode, x, order)
    T = promote_type(typeof(real(mode.c)), typeof(x))
    values = zeros(Complex{T}, min(order, 2) + 1)
    scales = zeros(T, length(values))
    for j in eachindex(mode.coefficients)
        l = mode.lmin + j - 1
        coefficient = mode.coefficients[j]
        if order == 0
            basis = spherical(mode.s, l, mode.m, x)
            term = coefficient * basis
            values[1] += term
            scales[1] += abs(term)
        else
            basis, first = spherical_pair(mode.s, l, mode.m, x)
            first_terms = (coefficient * basis, coefficient * first)
            for k = 1:2
                values[k] += first_terms[k]
                scales[k] += abs(first_terms[k])
            end
            if order >= 2
                # Differentiate each spherical basis with its own c=0 equation.
                # This is independent of the spheroidal equation being tested.
                s, m = mode.s, mode.m
                second =
                    (
                        2x * first -
                        (s + l * (l + 1) - s * (s + 1) - (m + s * x) ^ 2 / (1 - x * x)) * basis
                    ) / (1 - x * x)
                term = coefficient * second
                values[3] += term
                scales[3] += abs(term)
            end
        end
    end
    if order > 2
        A, B, C = angular_polynomials(mode)
        recurrence = derivative_values(
            ode_series(pshift(A, x), pshift(B, x), pshift(C, x), values[1], values[2], order),
        )
        # Keep the independently differentiated second derivative available to
        # callers; only higher derivatives use the spheroidal ODE recurrence.
        recurrence[3] = values[3]
        append!(scales, abs.(recurrence[4:end]))
        values = recurrence
    end
    (; values, scales)
end

"""Identify an isolated eigenvalue neighbourhood without changing its sheet."""
function angular_branch_radius(mode)
    degree = mode.lmin + length(mode.coefficients) - 1
    spectrum = eigvals(ComplexF64.(angular_matrix(mode.s, mode.m, ComplexF64(mode.c), degree)))
    distances = abs.(spectrum .- ComplexF64(mode.A))
    selected = argmin(distances)
    separation = minimum(distances[j] for j in eachindex(distances) if j != selected)
    uncertainty = 256eps(Float64) * max(1.0, abs(mode.A), degree ^ 2)
    separation > uncertainty || throw(
        ConvergenceError(
            "angular pointwise refinement cannot isolate this eigenvalue near a branch point",
        ),
    )
    separation / 4
end

"""
Re-solve the supplied eigenpair at fixed c. Starting from the stored coefficients,
rather than restarting a path from c=0, preserves a mode obtained on another sheet.
"""
function refine_angular_coefficients(mode, degree, branch_radius)
    c = Complex{BigFloat}(mode.c)
    A = Complex{BigFloat}(mode.A)
    n = degree - mode.lmin + 1
    n >= length(mode.coefficients) ||
        throw(ArgumentError("refinement cannot shorten the input expansion"))
    vector = zeros(Complex{BigFloat}, n)
    vector[eachindex(mode.coefficients)] .= mode.coefficients
    vector /= norm(vector)
    operator = angular_matrix(mode.s, mode.m, c, degree)
    residual_error = BigFloat(Inf)
    for _ = 1:12
        residual = operator * vector - A * vector
        residual_error = norm(residual) / max(one(BigFloat), abs(A))
        residual_error <= 256eps(BigFloat) && break
        bordered = [operator - A * I -vector; vector' zero(A)]
        correction = bordered \ vcat(-residual, zero(A))
        vector += correction[1:n]
        A += correction[end]
        vector /= norm(vector)
        abs(A - mode.A) < branch_radius || throw(
            ConvergenceError(
                "angular pointwise refinement left the supplied eigenvalue's isolated neighbourhood",
            ),
        )
    end
    residual_error = norm(operator * vector - A * vector) / max(one(BigFloat), abs(A))
    residual_error <= 1024eps(BigFloat) ||
        throw(ConvergenceError("angular high-precision eigenpair correction did not converge"))
    # The original dominant coefficient is a fixed phase anchor. A new argmax
    # or independently chosen phase could introduce jumps between evaluations.
    anchor = argmax(abs.(mode.coefficients))
    target = Complex{BigFloat}(mode.coefficients[anchor])
    target /= abs(target)
    vector *= target * conj(vector[anchor]) / abs(vector[anchor])
    AngularMode{BigFloat}(
        mode.s,
        mode.l,
        mode.m,
        c,
        A,
        A + c * c - 2mode.m * c,
        vector,
        mode.lmin,
        residual_error,
    )
end

"""
Return independent angular point data, optionally re-solving the same eigenpair.
The guard compares both a larger spectral expansion and higher arithmetic precision.
"""
function protected_angular_data(
    mode,
    x,
    order;
    precision = :auto,
    rtol = nothing,
    atol = 0,
    max_precision = 512,
    max_degree = 512,
)
    precision in (:auto, :native, :guarded) ||
        throw(ArgumentError("precision must be :auto, :native, or :guarded"))
    T = promote_type(typeof(real(mode.c)), typeof(float(x)))
    x = T(x)
    isfinite(x) && -1 <= x <= 1 ||
        throw(DomainError(x, "angular x=cos(theta) must lie in [-1,1]"))
    order > 0 && abs(x) == 1 && throw(DomainError(x, "angular derivatives require -1 < x < 1"))
    relative = isnothing(rtol) ? max(T(2e-13), 128eps(T)) : T(rtol)
    absolute = T(atol)
    isfinite(relative) &&
    relative >= 0 &&
    isfinite(absolute) &&
    absolute >= 0 &&
    (relative > 0 || absolute > 0) ||
        throw(ArgumentError("rtol/atol must be finite, nonnegative, and not both zero"))
    max_precision >= 64 || throw(ArgumentError("max_precision must be at least 64 bits"))
    max_degree >= mode.lmin ||
        throw(ArgumentError("max_degree is smaller than the angular basis minimum"))
    native = angular_expansion_data(mode, x, order)
    # This is a trigger estimate, not a coefficient-wise error certificate.
    # Eigenvalue/truncation convergence alone does not bound tiny point values.
    native_errors = max(64eps(T), 4T(mode.error)) .* native.scales
    acceptable =
        all(native_errors .<= absolute .+ relative .* abs.(native.values)) &&
        !all(iszero, native.scales)
    # Only endpoint weights give a structural zero here. An interior all-zero
    # floating expansion could instead have underflowed and still needs checking.
    structural_zero =
        order == 0 &&
        ((x == 1 && abs(mode.m + mode.s) > 0) || (x == -1 && abs(mode.m - mode.s) > 0))
    if precision == :native || structural_zero || (precision == :auto && acceptable)
        return (;
            mode,
            x,
            values = native.values,
            errors = native_errors,
            guarded = false,
            bits = Base.precision(T),
            degree = mode.lmin + length(mode.coefficients) - 1,
        )
    end
    branch_radius = angular_branch_radius(mode)
    original_degree = mode.lmin + length(mode.coefficients) - 1
    bits = max(192, Base.precision(T) + 64)
    degree = original_degree
    previous = nothing
    while bits <= max_precision && degree <= max_degree
        current = with_bigfloat_precision(bits) do
            refined = refine_angular_coefficients(mode, degree, branch_radius)
            point = BigFloat(x)
            data = angular_expansion_data(refined, point, order)
            (; mode = refined, x = point, values = data.values, scales = data.scales)
        end
        if !isnothing(previous)
            checked = with_bigfloat_precision(bits) do
                rounded = Complex{T}.(current.values)
                rounding = abs.(Complex{BigFloat}.(rounded) .- current.values)
                arithmetic =
                    128eps(BigFloat) * length(current.mode.coefficients) .* current.scales
                errors = 8abs.(current.values .- previous.values) .+ arithmetic .+ rounding
                acceptable = all(
                    errors .<= BigFloat(absolute) .+ BigFloat(relative) .* abs.(current.values),
                )
                (; acceptable, rounded, errors)
            end
            if checked.acceptable
                return (;
                    mode = current.mode,
                    x = current.x,
                    values = checked.rounded,
                    errors = T.(checked.errors),
                    guarded = true,
                    bits,
                    degree,
                )
            end
        end
        previous = current
        bits += 64
        degree += 16
    end
    throw(
        ConvergenceError(
            "angular pointwise refinement did not satisfy atol + rtol*abs(value) before max_precision=$max_precision or max_degree=$max_degree",
        ),
    )
end

"""
    spheroidal(mode, x; precision=:auto, rtol=2e-13, atol=0,
               max_precision=512, max_degree=512)

Evaluate S at `x=cos(theta)`. `:auto` retains native arithmetic when a cancellation
estimate is within the requested budget, and otherwise re-solves the same eigenpair
in BigFloat. `:guarded` always compares increased precision and spectral degree;
its acceptance budget includes final output rounding. `:native` disables that guard.

The guard requires its conservative successive-result error estimate to be at most
`atol + rtol*abs(S)` and throws on exhausted limits. This is numerical convergence
verification, not an interval proof. Near zeros, supply a meaningful `atol` when
relative accuracy cannot be resolved. The return type preserves the promoted input
floating type; the default `rtol` is at least 128 times its machine epsilon.
`mode.error` alone is not a pointwise relative-error certificate.
"""
function spheroidal(mode::AngularMode, x::Real; kwargs...)
    protected_angular_data(mode, x, 0; kwargs...).values[1]
end

(mode::AngularMode)(x::Real; kwargs...) = spheroidal(mode, x; kwargs...)

function angular_polynomials(mode)
    s, m, c, A = mode.s, mode.m, mode.c, mode.A
    θ = [one(c), zero(c), -one(c)]
    P = pmul(θ, θ)
    Q = pmul([zero(c), -2one(c)], θ)
    V = padd(
        pmul([s + A, -2c * s, c * c], θ),
        -pmul([m + zero(c), s + zero(c)], [m + zero(c), s + zero(c)]),
    )
    P, Q, V
end

"""
Return S,dS/dx,... at an interior angular point. The precision controls and error
budget of `spheroidal` apply separately to every returned component. First and
second derivatives differentiate the spherical bases independently; higher
derivatives use the seven-term ODE recurrence. Supply `atol` for unresolved zeros.
"""
function angular_derivatives(mode::AngularMode, x::Real, N::Integer = 2; kwargs...)
    N >= 0 || throw(ArgumentError("derivative order must be nonnegative"))
    abs(x) < 1 || throw(DomainError(x, "derivatives require -1 < x < 1"))
    protected_angular_data(mode, x, N; kwargs...).values
end
