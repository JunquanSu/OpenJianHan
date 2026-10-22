# Appendix B; MST recurrence from Fujita–Tagoshi, gr-qc/0410018, Eq. (2.10).
# The renormalized angular momentum nu is chosen so the minimal solutions from
# positive and negative n join in alpha_n*f_(n+1) + beta_n*f_n + gamma_n*f_(n-1)=0.
function mst_recurrence_coefficients(p, n, ν)
    t = n + ν
    s = p.s
    ε = p.epsilon
    κ = p.kappa
    τ = p.tau
    α = im * ε * κ * ((t + 1 + s) ^ 2 + ε ^ 2) * (t + 1 + im * τ) / ((t + 1) * (2t + 3))
    β =
        -p.lambda - s * (s + 1) +
        t * (t + 1) +
        ε ^ 2 +
        ε * (ε - p.m * p.a) +
        ε * (ε - p.m * p.a) * (s * s + ε ^ 2) / (t * (t + 1))
    γ = -im * ε * κ * ((t - s) ^ 2 + ε ^ 2) * (t - im * τ) / (t * (2t - 1))
    α, β, γ
end

"""Backward continued fractions for Rₙ=fₙ/fₙ₋₁ and Lₙ=fₙ/fₙ₊₁."""
function mst_ratios(p, ν, N)
    R = zeros(typeof(ν), N)
    L = similar(R)
    v = zero(ν)
    for n = N:-1:1
        a, b, c = mst_recurrence_coefficients(p, n, ν)
        v = -c / (b + a * v)
        R[n] = v
    end
    v = zero(ν)
    for n = (-N):-1
        a, b, c = mst_recurrence_coefficients(p, n, ν)
        v = -a / (b + c * v)
        L[-n] = v
    end
    R, L
end

function mst_equation(p, ν, N)
    R, L = mst_ratios(p, ν, N)
    a, b, c = mst_recurrence_coefficients(p, 0, ν)
    b + a * R[1] + c * L[1]
end

"""Minimal recurrence solution with `values[j] = f_(indices[j])` and f₀=1."""
struct MSTCoefficients{T <: AbstractFloat}
    nu::Complex{T}
    indices::UnitRange{Int}
    values::Vector{Complex{T}}
    residual::T
end

"""
Bidirectional minimal recurrence coefficients fₙ, normalized to f₀=1.
Designed for the low-frequency branch |omega| <= 0.1. Continued fractions are
evaluated backwards, and their depth is doubled to check the minimal solution.
"""
function mst_coefficients(
    p::TeukolskyMode{T};
    N = 40,
    depth = 128,
    tol = max(T(1e-28), 100eps(T)),
) where {T}
    abs(p.omega) <= T(0.1) ||
        throw(DomainError(p.omega, "low-frequency MST solver requires |omega| <= 0.1"))
    depth > 2N && N >= 8 || throw(ArgumentError("require depth > 2N and N >= 8"))
    ν = complex(T(p.l)) - T(0.4) * p.epsilon ^ 2
    iszero(imag(ν)) && (ν += im * eps(T) ^ (T(1) / 3))
    h = eps(T) ^ (T(1) / 3)
    for _ = 1:60
        F = mst_equation(p, ν, depth)
        abs(F) < tol && break
        d = (mst_equation(p, ν + h, depth) - mst_equation(p, ν - h, depth)) / (2h)
        isfinite(d) && !iszero(d) || throw(ConvergenceError("MST nu Newton derivative failed"))
        step = F / d
        abs(step) > T(0.25) && (step *= T(0.25) / abs(step))
        ν -= step
    end
    res = abs(mst_equation(p, ν, depth))
    res < max(tol, 1000eps(T)) ||
        throw(ConvergenceError("MST nu root did not converge (residual $res)"))
    R, L = mst_ratios(p, ν, depth)
    R2, L2 = mst_ratios(p, ν, 2depth)
    max(abs(R[1] - R2[1]), abs(L[1] - L2[1])) < max(tol, 1000eps(T)) ||
        throw(ConvergenceError("MST continued-fraction depth not converged"))
    f = zeros(Complex{T}, 2N + 1)
    f[N + 1] = 1
    for n = 1:N
        f[N + 1 + n] = f[N + n] * R[n]
        f[N + 1 - n] = f[N + 2 - n] * L[n]
    end
    MSTCoefficients{T}(ν, (-N):N, f, T(res))
end

# Arb supplies Tricomi U at the requested precision; the returned midpoint is a
# BigFloat complex value. Tail and CR diagnostics remain separate acceptance
# checks rather than treating this conversion as a rigorous solution enclosure.
function tricomi(a, b, z, bits)
    aa = Arblib.Acb(a; prec = bits)
    bb = Arblib.Acb(b; prec = bits)
    zz = Arblib.Acb(z; prec = bits)
    out = Arblib.Acb(; prec = bits)
    Arblib.hypgeom_u!(out, aa, bb, zz)
    isfinite(out) || throw(ConvergenceError("Tricomi U evaluation failed"))
    Complex{BigFloat}(out)
end

struct LowFrequencySeries{T <: AbstractFloat}
    mode::TeukolskyMode{T}
    branch::Symbol
    mst::MSTCoefficients{T}
    bits::Int
    weights::Vector{Complex{T}}
    weight_norm::Complex{T}
end

# Both log(z) and log(-z) occur in the outgoing normalization. Their principal
# branches and Tricomi U must be sampled on the same lateral bank. Shrinking
# the CR disc preserves that branch; moving the seed farther away does not.
function boundary_neighborhood(q::LowFrequencySeries, x)
    z = 2im * q.mode.epsilon * q.mode.kappa * (1 - x)
    dz = -2im * q.mode.epsilon * q.mode.kappa
    distance = abs(imag(z)) / abs(dz)
    min(abs(x), abs(1 - x), distance) / 2
end

function LowFrequencySeries(p::TeukolskyMode{T}, branch, cf::MSTCoefficients{T}, bits) where {T}
    weights = copy(cf.values)
    ν = cf.nu
    if branch == :out
        for (j, n) in enumerate(cf.indices)
            weights[j] *=
                pochhammer_ratio(ν + 1 + p.s - im * p.epsilon, ν + 1 - p.s + im * p.epsilon, n)
        end
    end
    norm = sum(
        branch == :out && isodd(n) ? -weights[j] : weights[j] for
        (j, n) in enumerate(cf.indices)
    )
    LowFrequencySeries{T}(p, branch, cf, bits, weights, norm)
end

"""
    low_frequency_series(mode, branch=:out; bits=192, N=40)

Confluent hypergeometric expansion (108), evaluated with Arb special functions.
MST coefficients and the special-function sum use the requested BigFloat
precision even when the eventual radial solution stores Float64 values.
"""
function low_frequency_series(
    p::TeukolskyMode,
    branch::Symbol = :out;
    bits = 192,
    N = 40,
    cf_tol = nothing,
)
    branch in (:in, :out) || throw(ArgumentError("branch must be :in or :out"))
    bits >= 80 ||
        throw(ArgumentError("at least 80 bits required for the low-frequency expansion"))
    with_bigfloat_precision(bits) do
        bp = TeukolskyMode(
            p.s,
            p.l,
            p.m,
            BigFloat(p.a),
            Complex{BigFloat}(p.omega);
            lambda = Complex{BigFloat}(p.lambda),
        )
        tolerance = isnothing(cf_tol) ? big"1e-40" : BigFloat(cf_tol)
        cf = mst_coefficients(
            bp;
            N = N,
            depth = max(128, 2N + 16),
            tol = max(tolerance, 1000eps(BigFloat)),
        )
        LowFrequencySeries(bp, branch, cf, bits)
    end
end

function low_frequency_pair(p; bits = 192, N = 40, cf_tol = nothing)
    incoming = low_frequency_series(p, :in; bits, N, cf_tol)
    outgoing = with_bigfloat_precision(bits) do
        LowFrequencySeries(incoming.mode, :out, incoming.mst, bits)
    end
    (incoming, outgoing)
end

"""Compute `(a)ₙ/(b)ₙ` for integer n by products, including negative n."""
function pochhammer_ratio(a, b, n)
    v = one(a)
    if n >= 0
        for j = 0:(n - 1)
            v *= (a + j) / (b + j)
        end
    else
        for j = n:-1
            v *= (b + j) / (a + j)
        end
    end
    v
end

series_value(q::LowFrequencySeries, x; adaptive = true) =
    low_frequency_value(q, x, Val(true); adaptive)
series_scalar(q::LowFrequencySeries, x; adaptive = true) =
    low_frequency_value(q, x, Val(false); adaptive)
series_scalar(q, x) = first(series_value(q, x))

# Walk outwards from n=0 and require three entire shells to be negligible in
# every computed derivative. Keep adaptive=false as an independent full-sum
# reference. CR sampling requests scalar values, not two unused U derivatives.
function low_frequency_value(
    q::LowFrequencySeries,
    x,
    ::Val{derivatives};
    adaptive = true,
) where {derivatives}
    with_bigfloat_precision(q.bits) do
        p = q.mode
        x = Complex{BigFloat}(x)
        ν = q.mst.nu
        z = 2im * p.epsilon * p.kappa * (1 - x)
        dz = -2im * p.epsilon * p.kappa
        outgoing = q.branch == :out
        sign = outgoing ? -1 : 1
        ρ =
            outgoing ? im * p.epsilon - p.s + im * p.tau - 1 :
            -im * p.epsilon + p.s + im * p.tau - 1
        a0 = ν + 1 + (outgoing ? p.s - im * p.epsilon : -p.s + im * p.epsilon)
        σ = outgoing ? -2im * p.epsilon * p.kappa : zero(ν)
        S = zero(ν)
        dS = S
        d2S = S
        N = last(q.mst.indices)
        weights = q.weights
        # exp(n*(log(z)-log(-z)))=(-1)^n for integral n on either sector.
        norm = outgoing ? exp(a0 * (log(z) - log(-z))) * q.weight_norm : q.weight_norm
        logz = log(z)
        small_shells = 0
        cutoff = 256eps(BigFloat)
        edge = zero(real(ν))
        shell = zero(real(ν))
        for k = 0:N
            shell = zero(real(ν))
            shell1 = shell
            shell2 = shell
            for n in (k == 0 ? (0,) : (k, -k))
                a = a0 + n
                b = 2n + 2ν + 2
                f = weights[N + 1 + n]
                U = tricomi(a, b, sign * z, q.bits)
                pow = exp(a * logz)
                v = f * pow * U
                S += v
                shell += abs(v)
                if derivatives
                    U1 = -a * sign * tricomi(a + 1, b + 1, sign * z, q.bits)
                    U2 = a * (a + 1) * tricomi(a + 2, b + 2, sign * z, q.bits)
                    d = f * pow * (U1 + a / z * U) * dz
                    d2 = f * pow * (U2 + 2a / z * U1 + a * (a - 1) / z ^ 2 * U) * dz ^ 2
                    dS += d
                    d2S += d2
                    shell1 += abs(d)
                    shell2 += abs(d2)
                end
            end
            k >= N - 2 && (edge += shell)
            small = shell < cutoff * abs(S)
            if derivatives
                small &= shell1 < cutoff * abs(dS) && shell2 < cutoff * abs(d2S)
            end
            small_shells = small ? small_shells + 1 : 0
            if adaptive && k >= max(8, p.l + abs(p.s) + 4) && small_shells >= 3
                break
            end
        end
        edge / max(abs(S), eps(BigFloat)) < big"1e-18" ||
            throw(ConvergenceError("low-frequency series tail too large; increase N or |x|"))
        pref = exp(σ * x + ρ * log(1 - x)) / norm
        derivatives || return pref * S
        L = σ - ρ / (1 - x)
        Lp = -ρ / (1 - x) ^ 2
        (pref * S, pref * (dS + L * S), pref * (d2S + 2L * dS + (L ^ 2 + Lp) * S))
    end
end
