"""
    TeukolskyMode(s, l, m, a, omega; lambda=nothing)

Subextremal Kerr mode in units `G = c = M = 1`. The separation constant
`lambda = A + (a*omega)^2 - 2m*a*omega` is computed by the angular solver unless
supplied. The transformed equation uses `kappa = sqrt(1-a^2)`,
`epsilon = 2omega`, and `tau = (epsilon-m*a)/kappa`.
"""
struct TeukolskyMode{T <: AbstractFloat}
    s::Int
    l::Int
    m::Int
    a::T
    omega::Complex{T}
    lambda::Complex{T}
    kappa::T
    epsilon::Complex{T}
    tau::Complex{T}
end

function TeukolskyMode(
    s::Integer,
    l::Integer,
    m::Integer,
    a::Real,
    omega::Number;
    lambda = nothing,
    angular_tol = nothing,
)
    check_indices(s, l, m)
    T = promote_type(typeof(float(a)), typeof(float(real(omega))))
    a = T(a)
    ω = Complex{T}(omega)
    isfinite(a) && abs(a) < 1 || throw(DomainError(a, "requires subextremal |a| < 1"))
    isfinite(ω) && !iszero(ω) || throw(DomainError(ω, "requires finite nonzero omega"))
    κ = sqrt((1 - a) * (1 + a))
    ε = 2ω
    τ = (ε - m * a) / κ
    abs(ε + τ) > 32eps(T) * max(one(T), abs(ε), abs(τ)) || throw(
        DomainError(
            ω,
            "synchronous frequency omega=m*a/(2*rplus) requires a logarithmic solution",
        ),
    )
    λ =
        isnothing(lambda) ? separation_constant(s, l, m, a * ω; tol = angular_tol) :
        Complex{T}(lambda)
    isfinite(λ) || throw(ArgumentError("lambda must be finite"))
    TeukolskyMode{T}(s, l, m, a, ω, λ, κ, ε, τ)
end

"""Return `(rplus, rminus) = (1+kappa, 1-kappa)`."""
horizon_radii(p::TeukolskyMode) = (1 + p.kappa, 1 - p.kappa)

"""Map a physical radius to `x = (rplus-r)/(2kappa)`; the exterior has `x < 0`."""
xcoordinate(p::TeukolskyMode, r) = (1 + p.kappa - r) / (2p.kappa)

"""Inverse of `xcoordinate`."""
rcoordinate(p::TeukolskyMode, x) = 1 + p.kappa - 2p.kappa * x

function tortoise(p::TeukolskyMode, r::Real)
    rp, rm = horizon_radii(p)
    r > rp || throw(DomainError(r, "requires r > rplus"))
    r + rp / p.kappa * log((r - rp) / 2) - rm / p.kappa * log((r - rm) / 2)
end

delta(p, r) = (r - 1 - p.kappa) * (r - 1 + p.kappa)

function potential(p::TeukolskyMode, r)
    K = (r * r + p.a * p.a) * p.omega - p.m * p.a
    p.lambda - 4im * p.s * p.omega * r - (K * K - 2im * p.s * (r - 1) * K) / delta(p, r)
end

"""
Return ascending coefficients `(b, c)` of the transformed radial equation
`x*(1-x)*P'' + b(x)*P' + c(x)*P = 0`. All derivatives here are with respect to x.
"""
function p_equation(p)
    s, ε, κ, τ, λ = p.s, p.epsilon, p.kappa, p.tau, p.lambda
    b = (1 - s - im * (ε + τ), -2 * (1 - im * ε * κ - im * τ), -2im * ε * κ)
    c = (
        λ - ε ^ 2 + im * ε * κ * (1 - 2s) + s * (s + 1) + τ * (im + τ),
        2ε * κ * (-im + im * s + ε - τ),
    )
    b, c
end

"""
Boundary expansion of P with leading coefficient one.

The polynomial variable is x at the horizon and 1/x at infinity; `exponent`
and `exponential` encode the factors `(-x)^exponent * exp(exponential*x)`.
The radius bounds the accepted boundary domain. Query-only infinity truncation
tables leave the full coefficients used by continuation and CR checks intact.
"""
struct LocalSeries{T <: AbstractFloat}
    kind::Symbol
    coefficients::Vector{Complex{T}}
    exponent::Complex{T}
    exponential::Complex{T}
    radius::T
    residual::T
    evaluation_radii::Vector{T}
    evaluation_orders::Vector{Int}
end

boundary_neighborhood(basis, x) = min(abs(x), abs(1 - x)) / 2

function LocalSeries{T}(kind, coefficients, exponent, exponential, radius, residual) where {T}
    radii = T[]
    orders = Int[]
    if kind == :infinity && T === Float64
        # Triangle bounds for the omitted value and its first two scaled
        # derivatives. Each bin uses its *smallest* radius, so it is valid
        # throughout the bin, with no query-time coefficient scan.
        r = radius
        terms = zeros(T, length(coefficients))
        for _ = 1:18
            q = inv(r)
            pow = one(T)
            for n = 0:(length(coefficients) - 1)
                terms[n + 1] = abs(coefficients[n + 1]) * pow * max(1, n * (n + 1))
                pow *= q
            end
            tail = zero(T)
            N = length(coefficients) - 1
            for n = (length(coefficients) - 1):-1:3
                tail + terms[n + 1] <= eps(T) || break
                tail += terms[n + 1]
                N = n - 1
            end
            push!(radii, r)
            push!(orders, N)
            r *= 2
        end
    end
    LocalSeries{T}(kind, coefficients, exponent, exponential, radius, residual, radii, orders)
end

"""
    horizon_series(mode, branch=:in; order=32, tol=1e-14)

Frobenius expansion at x=0 for the incoming or outgoing horizon basis P.
The coefficient of the leading Frobenius power is one; this differs from
unit physical transmission normalization by `normalization_factors(mode)`.
"""
function horizon_series(
    p::TeukolskyMode{T},
    branch::Symbol = :in;
    order = 32,
    tol = T(1e-14),
) where {T}
    branch in (:in, :out) || throw(ArgumentError("branch must be :in or :out"))
    order >= 4 && tol > 0 || throw(ArgumentError("order >= 4 and tol > 0 required"))
    b, c = p_equation(p)
    ρ = branch == :in ? zero(p.omega) : 1 - b[1]
    a = zeros(Complex{T}, order + 1)
    a[1] = 1
    for n = 1:order
        u = n + ρ - 1
        v = (-u * (u - 1) + b[2] * u + c[1]) * a[n]
        n >= 2 && (v += (b[3] * (u - 1) + c[2]) * a[n - 1])
        den = (n + ρ) * (n + ρ - 1 + b[1])
        iszero(den) && throw(ConvergenceError("resonant Frobenius recurrence"))
        a[n + 1] = -v / den
    end
    rad = T(0.6)
    for n = (order - 3):order
        !iszero(a[n + 1]) && (rad = min(rad, (tol / abs(a[n + 1])) ^ (one(T) / n)))
    end
    LocalSeries{T}(:horizon, a, ρ, zero(ρ), T(0.8) * rad, zero(T))
end

function infinity_coefficients(p, branch, N)
    branch in (:in, :out) || throw(ArgumentError("branch must be :in or :out"))
    b, c = p_equation(p)
    σ = branch == :in ? zero(p.omega) : -2im * p.epsilon * p.kappa
    ρ =
        branch == :in ? -im * p.epsilon + p.s + im * p.tau - 1 :
        im * p.epsilon - p.s + im * p.tau - 1
    B2 = b[3] - 2σ
    B1 = b[2] + 2σ - 2ρ
    B0 = b[1] + 2ρ
    C0 = 2σ * ρ - ρ * (ρ - 1) + b[1] * σ + b[2] * ρ + c[1]
    Cm = ρ * (ρ - 1 + b[1])
    a = zeros(typeof(p.omega), N + 1)
    a[1] = 1
    for n = 1:N
        v = (-(n - 1) * n - (n - 1) * B1 + C0) * a[n]
        n >= 2 && (v += ((n - 2) * (n - 1) - (n - 2) * B0 + Cm) * a[n - 1])
        a[n + 1] = v / (n * B2)
    end
    a, ρ, σ, (B0, B1, B2, Cm, C0)
end

function infinity_residual(a, x, co)
    v, d, d2 = series_value(a, inv(x))
    d2 = d2 / x ^ 4 + 2d / x ^ 3
    d = -d / x ^ 2
    b0, b1, b2, cm, c0 = co
    terms = (x * (1 - x) * d2, (b0 + b1 * x + b2 * x * x) * d, (c0 + cm / x) * v)
    abs(sum(terms)) / max(maximum(abs.(terms)), floatmin(typeof(real(x))))
end

"""Optimal inverse-power truncation with the independent Appendix D residual check."""
function infinity_series(
    p::TeukolskyMode{T},
    branch::Symbol = :out;
    max_order = 180,
    tol = T(1e-14),
) where {T}
    max_order >= 12 && tol > 0 || throw(ArgumentError("max_order >= 12 and tol > 0 required"))
    all, ρ, σ, co = infinity_coefficients(p, branch, max_order)
    best = T(Inf)
    N = 12
    for n = 12:max_order
        aa = abs(all[n + 1])
        isfinite(aa) || break
        iszero(aa) && continue
        r = exp((log(aa) - log(tol)) / n)
        if r < best
            best = r
            N = n
        end
    end
    isfinite(best) || throw(ConvergenceError("no finite infinity truncation found"))
    a = all[1:(N + 1)]
    rad = max(T(2), T(1.15) * best)
    residual = T(Inf)
    for _ = 1:100
        residual = infinity_residual(a, complex(-rad), co)
        residual < max(tol, T(50) * eps(T)) && break
        rad *= T(1.1)
    end
    residual < max(tol, T(50) * eps(T)) ||
        throw(ConvergenceError("infinity residual check failed"))
    LocalSeries{T}(:infinity, a, ρ, σ, rad, residual)
end

function series_value(a::LocalSeries, x)
    if a.kind == :horizon
        v, d, d2 = series_value(a.coefficients, x)
    else
        v, d, d2 = series_value(a.coefficients, inv(x))
        d2 = d2 / x ^ 4 + 2d / x ^ 3
        d = -d / x ^ 2
    end
    pref = phase_prefactor(a.exponential, a.exponent, zero(a.exponent), x)
    L = a.exponential + a.exponent / x
    (pref * v, pref * (d + L * v), pref * (d2 + 2L * d + (L * L - a.exponent / x ^ 2) * v))
end

# CR stencils need values only. Keep their real/imaginary samples independent
# without differentiating every polynomial another twelve times per patch.
function series_scalar(a::LocalSeries, x)
    z = a.kind == :horizon ? x : inv(x)
    phase_prefactor(a.exponential, a.exponent, zero(a.exponent), x) *
    series_scalar(a.coefficients, z)
end

@inline function infinity_query_state(a::LocalSeries, x::Real)
    k = searchsortedlast(a.evaluation_radii, abs(x))
    k == 0 && return series_value(a.coefficients, inv(x))
    series_value_prefix(a.coefficients, inv(x), a.evaluation_orders[k] + 1)
end

# For real exterior queries, combine the infinity P prefactor with R=T*P
# before evaluation. log(1-x)=log(-x)+log1p(-1/x) removes the large cancelling
# tau terms. The boundary continuation and CR checks still use the full basis.
function physical_infinity_value(p, a::LocalSeries, x::Real, branch::Symbol)
    v, d, d2 = infinity_query_state(a, x)
    d2 = d2 / x ^ 4 + 2d / x ^ 3
    d = -d / x ^ 2
    σ = (branch == :in ? im : -im) * p.epsilon * p.kappa
    α = branch == :in ? -1 - im * p.epsilon : -2p.s - 1 + im * p.epsilon
    η = im * (p.epsilon - p.tau) / 2
    aa = σ * x
    bb = α * log(-x)
    cc = η * log1p(-inv(x))
    phase = aa + bb + cc
    if typeof(real(phase)) === Float64 && max(abs(aa), abs(bb), abs(cc)) > 128
        z = Double64(x)
        wide =
            Complex{Double64}(σ) * z +
            Complex{Double64}(α) * log(-z) +
            Complex{Double64}(η) * log1p(-inv(z))
        hi = ComplexF64(wide)
        lo = ComplexF64(wide - Complex{Double64}(hi))
        F = exp(hi) * exp(lo)
    else
        F = exp(phase)
    end
    L = σ + α / x + η / (x * (x - 1))
    Lp = -α / x ^ 2 - η * (2x - 1) / (x ^ 2 * (x - 1) ^ 2)
    (
        F * v,
        -F * (d + L * v) / (2p.kappa),
        F * (d2 + 2L * d + (L * L + Lp) * v) / (4p.kappa ^ 2),
    )
end

# Large phase errors become visible to independent CR stencils long before they
# dominate the function value. Recompute only the elementary phase in guard
# precision; retain Float64 recurrences and result storage. Double-double
# arithmetic supplies ~106 significand bits without allocating MPFR objects.
function phase_prefactor(σ, ρ, η, x)
    a = σ * x
    b = ρ * log(-x)
    c = η * log(1 - x)
    phase = a + b + c
    if typeof(real(phase)) === Float64 && max(abs(a), abs(b), abs(c)) > 128
        # Keep the wide-exponent safety of the original MPFR path for extreme
        # inputs; normal exterior modes use fixed-size double-double numbers.
        if !all(isfinite, (a, b, c)) || !(1e-150 < abs(x) < 1e150)
            return with_bigfloat_precision(128) do
                zb = Complex{BigFloat}(x)
                ComplexF64(
                    exp(
                        Complex{BigFloat}(σ) * zb +
                        Complex{BigFloat}(ρ) * log(-zb) +
                        Complex{BigFloat}(η) * log(1 - zb),
                    ),
                )
            end
        end
        z = Complex{Double64}(x)
        if iszero(imag(x)) && real(x) < 0
            phase_wide =
                Complex{Double64}(σ) * real(z) +
                Complex{Double64}(ρ) * log(-real(z)) +
                Complex{Double64}(η) * log(1 - real(z))
        else
            phase_wide =
                Complex{Double64}(σ) * z +
                Complex{Double64}(ρ) * log(-z) +
                Complex{Double64}(η) * log(1 - z)
        end
        # Do not discard the low part of a large phase before taking sin/cos.
        # exp(hi)*exp(lo) uses libm while preserving the guarded argument.
        hi = ComplexF64(phase_wide)
        lo = ComplexF64(phase_wide - Complex{Double64}(hi))
        return exp(hi) * exp(lo)
    end
    exp(phase)
end

"""
    ordinary_series(mode, x0, y, dy; order=40)

Return Taylor coefficients of P about x0 from `(P(x0), P'(x0)) = (y, dy)`.
The unnormalized state remains regular at zeros of P.
"""
function ordinary_series(p::TeukolskyMode, x0, y, dy; order = 40)
    order >= 1 || throw(ArgumentError("order must be at least one"))
    b, c = p_equation(p)
    A0 = x0 * (1 - x0)
    A1 = 1 - 2x0
    iszero(A0) && throw(DomainError(A0, "ordinary expansion at a singular point"))
    B0 = b[1] + b[2] * x0 + b[3] * x0 ^ 2
    B1 = b[2] + 2b[3] * x0
    C0 = c[1] + c[2] * x0
    a = Vector{promote_type(typeof(A0), typeof(B0), typeof(C0), typeof(y), typeof(dy))}(
        undef,
        order + 1,
    )
    a[1] = y
    a[2] = dy
    # The transformed equation has degrees (2,2,1), so the generic polynomial
    # convolution reduces to this three-term recurrence (Appendix C).
    @inbounds for n = 0:(order - 2)
        # Preserve the summation order of the generic ODE recurrence. Regrouping
        # its terms needlessly amplifies phase error near an extremal horizon.
        v = zero(eltype(a))
        n >= 1 && (v += A1 * (n + 1) * n * a[n + 2])
        n >= 2 && (v += -one(x0) * n * (n - 1) * a[n + 1])
        v += B0 * (n + 1) * a[n + 2]
        n >= 1 && (v += B1 * n * a[n + 1])
        n >= 2 && (v += b[3] * (n - 1) * a[n])
        v += C0 * a[n + 1]
        n >= 1 && (v += c[2] * a[n])
        a[n + 3] = -v / (A0 * (n + 2) * (n + 1))
    end
    a
end

"""
Return `(T, (log T)', (log T)'')` for the change of unknown `R = T*P`.
Primes refer to x; converting a state to physical r derivatives also uses
`dx/dr = -1/(2kappa)`. Principal logarithms are used throughout the exterior.
"""
function transformation(p, x)
    A = -p.s - im * (p.epsilon + p.tau) / 2
    B = im * (p.epsilon - p.tau) / 2
    F = phase_prefactor(im * p.epsilon * p.kappa, A, B, x)
    L = im * p.epsilon * p.kappa + A / x - B / (1 - x)
    Lp = -A / x ^ 2 - B / (1 - x) ^ 2
    F, L, Lp
end

"""Convert `(P, P_x, P_xx)` to the public state `(R, R_r, R_rr)`."""
function to_radial(p, x, state)
    transformed_radial_state(p, state, transformation(p, x))
end

# Keep this arithmetic in its caller. An out-of-line call adds another returned
# tuple and call boundary to every scalar Taylor query after sharing the helper
# with the paired API.
@inline function transformed_radial_state(p, state, transform)
    F, L, Lp = transform
    y, d, d2 = state
    (
        F * y,
        -F * (d + L * y) / (2p.kappa),
        F * (d2 + 2L * d + (L ^ 2 + Lp) * y) / (4p.kappa ^ 2),
    )
end

function radial_polynomials(p)
    T = typeof(p.omega)
    D = T[p.a ^ 2, -2, 1]
    K = T[p.a ^ 2 * p.omega - p.m * p.a, 0, p.omega]
    A = pmul(D, D)
    B = 2 * (p.s + 1) * pmul(T[-1, 1], D)
    C = padd(
        padd(-pmul(T[p.lambda, -4im * p.s * p.omega], D), pmul(K, K)),
        -2im * p.s * pmul(T[-1, 1], K),
    )
    A, B, C
end

"""Physical amplitudes of the four unit-leading-coefficient local P bases."""
function normalization_factors(p)
    κ = p.kappa
    rp = 1 + κ
    ω = p.omega
    s = p.s
    k = ω - p.m * p.a / (2rp)
    h_in = exp(s * log(4κ ^ 2) + 2im * k * log(κ) + im * k * rp)
    h_out = exp(-2im * k * log(κ) - im * k * rp)
    i_in = exp(log(2κ) + 2im * ω * log(κ) + im * ω * rp)
    i_out = exp((2s + 1) * log(2κ) - 2im * ω * log(κ) - im * ω * rp)
    (h_in, h_out, i_in, i_out)
end

"""Integrating factor making `iota * (P₁*P₂' - P₁'*P₂)` independent of x."""
function iota(p, x)
    exp(
        2im * p.kappa * p.epsilon * x +
        (p.s - im * p.tau + im * p.epsilon + 1) * log(1 - x) +
        (1 - p.s - im * p.tau - im * p.epsilon) * log(-x),
    )
end
