# Normal form X''=fX, R=E X. Derive the quartic from the physical ODE,
# rather than transcribing the inconsistent printed alpha_1 in Eq. (65).
function normal_numerator(p)
    _, _, C = radial_polynomials(p)
    cr = pshift(C, 1 + p.kappa)
    cr .*= [(-2p.kappa) ^ j for j = 0:4]
    s = p.s
    padd(cr / (-4p.kappa ^ 2), -(s + 1) / 2 * [1, -2, 2] + (s + 1) ^ 2 / 4 * [1, -4, 4])
end

normal_potential(p::TeukolskyMode, x) = evalpoly(x, normal_numerator(p)) / (x ^ 2 * (1 - x) ^ 2)

"""
Zeros of the normal-form potential, together with its singularities 0 and 1.
The companion-matrix roots use Float64 to limit candidate WKB radii. Actual
expansion coefficients retain the mode's working precision, and each candidate
still has to pass the separate residual, truncation, and CR acceptance checks.
"""
function turning_points(p::TeukolskyMode)
    (zeros = normal_turning_points(normal_numerator(p)), singularities = (0, 1))
end

function normal_turning_points(a)
    M = zeros(ComplexF64, 4, 4)
    for j = 1:3
        M[j + 1, j] = 1
    end
    M[:, 4] = -ComplexF64.(a[1:4] / a[5])
    eigvals(M)
end

"""
Mode-dependent normal-form data reused within one solution construction.

The quartic and its roots are independent of the expansion center. Keeping
them here avoids repeated polynomial construction and eigenproblems without
introducing a process-wide mode cache or changing precision.
"""
struct WKBModeData{T <: AbstractFloat}
    numerator::Vector{Complex{T}}
    turning_points::Vector{ComplexF64}
end

function WKBModeData(p::TeukolskyMode{T}) where {T}
    numerator = normal_numerator(p)
    WKBModeData{T}(numerator, normal_turning_points(numerator))
end

normal_potential(data::WKBModeData, x) = evalpoly(x, data.numerator) / (x ^ 2 * (1 - x) ^ 2)

"""
Ordinary-point WKB data for the normal-form unknown X satisfying X'' = f*X.

Each vector contains Taylor coefficients about `center`. `combined` caches the
two signed sums of correction polynomials for fast queries; the separate
`corrections` remain available for the lower-order acceptance comparison.
"""
struct WKBLocal{T <: AbstractFloat}
    center::Complex{T}
    beta::Complex{T}
    eta::Vector{Complex{T}}
    prefactor::Vector{Complex{T}}
    corrections::Vector{Vector{Complex{T}}}
    combined::NTuple{2, Vector{Complex{T}}}
    radius::T
end

function combine_wkb_corrections(corrections, beta, sign)
    a = zeros(typeof(beta), maximum(length, corrections))
    fac = one(beta)
    for correction in corrections
        for j in eachindex(correction)
            a[j] += fac * correction[j]
        end
        fac *= sign / beta
    end
    a
end

"""Ordinary-point large-frequency expansion, Eqs. (60–78), to arbitrary order."""
function wkb_local(p::TeukolskyMode{T}, x0; order = 10, degree = 36) where {T}
    wkb_local(p, x0, WKBModeData(p); order, degree)
end

function wkb_local(
    p::TeukolskyMode{T},
    x0,
    data::WKBModeData{T};
    order = 10,
    degree = 36,
) where {T}
    degree >= order + 4 && order >= 1 ||
        throw(ArgumentError("degree >= order+4, order >= 1 required"))
    x0 = Complex{T}(x0)
    iszero(x0) || iszero(1 - x0) ? throw(DomainError(x0, "singular WKB center")) : nothing
    den = pshift(Complex{T}[0, 0, 1, -2, 1], x0)
    f = pdiv(pshift(data.numerator, x0), den, degree)
    iszero(f[1]) && throw(DomainError(x0, "WKB turning point"))
    β = sqrt(f[1])
    f /= f[1]
    sq = ppow(f, T(0.5), degree)
    invsq = ppow(f, T(-0.5), degree)
    num = padd(4pmul(f, pder(pder(f)), degree - 2), -5pmul(pder(f), pder(f), degree - 2))
    φ = pdiv(num, 16pmul(pmul(f, f, degree), f, degree), degree - 2)
    kernel = pmul(φ, sq, degree - 2)
    As = Vector{Complex{T}}[[one(β)]]
    for n = 1:order
        N = degree - n
        an = padd(-pmul(pder(As[end]), invsq, N) / 2, pint(pmul(kernel, As[end], N - 1)) / 2)
        push!(As, an[1:min(end, N + 1)])
    end
    roots = data.turning_points
    rad = T(0.45) * min(abs(x0), abs(1 - x0), minimum(abs.(x0 .- roots)))
    sums = (combine_wkb_corrections(As, β, 1), combine_wkb_corrections(As, β, -1))
    WKBLocal{T}(x0, β, pint(sq), ppow(f, T(-0.25), degree), As, sums, rad)
end

# The scalar path follows precisely the value arithmetic of wkb_basis. CR
# stencils still sample both complex directions independently; they simply avoid
# computing two derivatives that the finite-difference stencil does not use.
function wkb_basis_scalar(w::WKBLocal, x, sign::Int)
    z = x - w.center
    η = series_scalar(w.eta, z)
    h = series_scalar(w.prefactor, z)
    S = series_scalar(w.combined[sign == 1 ? 1 : 2], z)
    e = exp(sign * w.beta * η)
    y = h * S
    e * y
end

# Construction checks evaluate the signed bases separately. Preserve this
# arithmetic order: reassociation can change acceptance decisions near roundoff.
function wkb_basis(w::WKBLocal, x, sign::Int; terms = length(w.corrections))
    sign in (-1, 1) || throw(ArgumentError("WKB sign must be +/-1"))
    z = x - w.center
    η, dη, d2η = series_value(w.eta, z)
    h, dh, d2h = series_value(w.prefactor, z)
    if terms == length(w.corrections)
        S, dS, d2S = series_value(w.combined[sign == 1 ? 1 : 2], z)
    else
        S = zero(η)
        dS = S
        d2S = S
        for n = 0:(terms - 1)
            v, d, d2 = series_value(w.corrections[n + 1], z)
            fac = (sign / w.beta) ^ n
            S += fac * v
            dS += fac * d
            d2S += fac * d2
        end
    end
    L = sign * w.beta * dη
    e = exp(sign * w.beta * η)
    y = h * S
    dy = dh * S + h * dS
    d2y = d2h * S + 2dh * dS + h * d2S
    (e * y, e * (dy + L * y), e * (d2y + 2L * dy + (L ^ 2 + sign * w.beta * d2η) * y))
end

# Accepted-patch queries share the phase and prefactor evaluations for the two
# signs. This faster evaluation is deliberately separate from acceptance tests.
function wkb_weighted(w::WKBLocal, x, weights; terms = length(w.corrections))
    terms == length(w.corrections) ||
        return combine_states(wkb_basis(w, x, 1; terms), wkb_basis(w, x, -1; terms), weights...)
    z = x isa Real && iszero(imag(w.center)) ? x - real(w.center) : x - w.center
    _wkb_weighted(w, z, weights)
end

function _wkb_weighted(w, z, weights)
    η, dη, d2η = series_value(w.eta, z)
    h, dh, d2h = series_value(w.prefactor, z)
    S1, dS1, d2S1 = series_value(w.combined[1], z)
    S2, dS2, d2S2 = series_value(w.combined[2], z)
    L = w.beta * dη
    Lp = w.beta * d2η
    e1 = weights[1] * exp(w.beta * η)
    e2 = weights[2] * exp(-w.beta * η)
    v = e1 * S1 + e2 * S2
    d = e1 * (dS1 + L * S1) + e2 * (dS2 - L * S2)
    d2 = e1 * (d2S1 + 2L * dS1 + (L * L + Lp) * S1) + e2 * (d2S2 - 2L * dS2 + (L * L - Lp) * S2)
    (h * v, dh * v + h * d, d2h * v + 2dh * d + h * d2)
end

function normal_to_p(p, x, state)
    # P=(E/T)X, all derivatives in x.
    q = -(p.s + 1) / 2
    E = exp(q * (log(-x) + log(1 - x)))
    LE = q * (1 / x - 1 / (1 - x))
    LEp = q * (-1 / x ^ 2 - 1 / (1 - x) ^ 2)
    F, LT, LTp = transformation(p, x)
    v, d, d2 = state
    L = LE - LT
    g = E / F
    (g * v, g * (d + L * v), g * (d2 + 2L * d + (L ^ 2 + LEp - LTp) * v))
end

function normal_to_p_scalar(p, x, value)
    q = -(p.s + 1) / 2
    E = exp(q * (log(-x) + log(1 - x)))
    A = -p.s - im * (p.epsilon + p.tau) / 2
    B = im * (p.epsilon - p.tau) / 2
    F = phase_prefactor(im * p.epsilon * p.kappa, A, B, x)
    g = E / F
    g * value
end

# Direct physical evaluation avoids converting X -> P -> R, which otherwise
# evaluates and cancels the same large-phase transformation twice per query.
function normal_to_radial(p, x, state)
    transformed_radial_state(p, state, normal_radial_transformation(p, x))
end

function normal_radial_transformation(p, x)
    q = -(p.s + 1) / 2
    E = exp(q * (log(-x) + log(1 - x)))
    L = q * (1 / x - 1 / (1 - x))
    Lp = q * (-1 / x ^ 2 - 1 / (1 - x) ^ 2)
    E, L, Lp
end

struct WKBHorizon{T <: AbstractFloat}
    exponent::Complex{T}
    phase::Vector{Complex{T}}
    prefactor::Vector{Complex{T}}
    corrections::Vector{Vector{Complex{T}}}
end

"""
    wkb_horizon(mode, branch; order=12, degree=32)

Regular-singular high-frequency expansion (79–92). Uses log(-x) and normalizes
the truncated correction sum at x=0, avoiding branch-dependent phase constants.
"""
function wkb_horizon(
    p::TeukolskyMode{T},
    branch::Symbol = :in;
    order = 12,
    degree = 32,
) where {T}
    branch in (:in, :out) || throw(ArgumentError("branch must be :in or :out"))
    degree >= 4 && order >= 1 || throw(ArgumentError("degree >= 4, order >= 1 required"))
    α = normal_numerator(p)
    abs(α[1]) > eps(T) || throw(ConvergenceError("degenerate horizon WKB potential"))
    g = pdiv(α / α[1], Complex{T}[1, -2, 1], degree + 2) # f/alpha0 = g/x²
    h = ppow(g, T(0.5), degree + 2)
    ih = ppow(g, T(-0.5), degree + 2)
    # eta=log(-x)+J(x), J'= (h-1)/x
    J = pint(h[2:end])
    # phi - 1/4 = [1/(4g)+x g'/(4g²)+x² g''/(4g²)
    #                 -5 x² g'^2/(16g³)] - 1/4.
    invg = ppow(g, -one(T), degree + 2)
    g2 = pmul(g, g, degree + 2)
    g3 = pmul(g2, g, degree + 2)
    H = invg / 4
    H[1] -= T(1) / 4
    H = padd(H, vcat(zero(α[1]), pdiv(pder(g), 4g2, degree + 1)))
    H = padd(H, vcat(zeros(Complex{T}, 2), pdiv(pder(pder(g)), 4g2, degree)))
    H = padd(
        H,
        vcat(zeros(Complex{T}, 2), -5pdiv(pmul(pder(g), pder(g), degree), 16g3, degree)),
    )
    K = pmul(H, h, degree + 1)[2:end] # (phi-1/4)*h/x
    Bs = Vector{Complex{T}}[[one(α[1])]]
    for _ = 1:order
        b = Bs[end]
        nxt = padd(
            padd(b, -vcat(zero(α[1]), pmul(pder(b), ih, degree - 1))),
            pint(pmul(K, b, degree - 1)),
        )
        push!(Bs, nxt[1:min(end, degree + 1)])
    end
    # Physical exponents fix which root of Lambda(Lambda-1)=alpha0 is used.
    ρ = branch == :in ? -p.s - im * (p.epsilon + p.tau) / 2 : im * (p.epsilon + p.tau) / 2
    Λ = ρ + (p.s + 1) / 2
    WKBHorizon{T}(Λ, J, ppow(g, T(-0.25), degree), Bs)
end

function horizon_wkb_value(p, w::WKBHorizon, x)
    Λ = w.exponent
    S = zero(Λ)
    dS = S
    d2S = S
    norm = S
    for n = 0:(length(w.corrections) - 1)
        v, d, d2 = series_value(w.corrections[n + 1], x)
        fac = (2Λ) ^ (-n)
        S += v * fac
        dS += d * fac
        d2S += d2 * fac
        norm += w.corrections[n + 1][1] * fac
    end
    h, dh, d2h = series_value(w.prefactor, x)
    J, dJ, d2J = series_value(w.phase, x)
    q = -(p.s + 1) / 2
    ρ = Λ - (p.s + 1) / 2
    F = exp(ρ * log(-x) + q * log(1 - x) + (Λ - one(Λ) / 2) * J) / norm
    L = ρ / x - q / (1 - x) + (Λ - one(Λ) / 2) * dJ
    Lp = -ρ / x ^ 2 - q / (1 - x) ^ 2 + (Λ - one(Λ) / 2) * d2J
    v = h * S
    d = dh * S + h * dS
    d2 = d2h * S + 2dh * dS + h * d2S
    R = F * v
    Rx = F * (d + L * v)
    Rxx = F * (d2 + 2L * d + (L ^ 2 + Lp) * v)
    # Return the same P basis as horizon_series, including its normalization.
    G, LT, LTp = transformation(p, x)
    (R / G, (Rx - LT * R) / G, (Rxx - 2LT * Rx + (LT ^ 2 - LTp) * R) / G)
end
