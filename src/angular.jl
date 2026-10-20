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

"""Evaluate an angular eigenmode at `x = cos(theta)` in [-1,1]."""
function spheroidal(mode::AngularMode, x::Real)
    sum(
        mode.coefficients[j] * spherical(mode.s, mode.lmin + j - 1, mode.m, x) for
        j in eachindex(mode.coefficients)
    )
end

(mode::AngularMode)(x::Real) = spheroidal(mode, x)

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

"""Return S,dS/dx,... at an interior angular point using the seven-term ODE recurrence."""
function angular_derivatives(mode::AngularMode, x::Real, N::Integer = 2)
    N >= 0 || throw(ArgumentError("derivative order must be nonnegative"))
    abs(x) < 1 || throw(DomainError(x, "derivatives require -1 < x < 1"))
    T = typeof(real(mode.c))
    x = T(x)
    y = zero(mode.c)
    d = y
    for j in eachindex(mode.coefficients)
        v, w = spherical_pair(mode.s, mode.lmin + j - 1, mode.m, x)
        y += mode.coefficients[j] * v
        d += mode.coefficients[j] * w
    end
    N == 0 && return [y]
    A, B, C = angular_polynomials(mode)
    derivative_values(ode_series(pshift(A, x), pshift(B, x), pshift(C, x), y, d, N))
end
