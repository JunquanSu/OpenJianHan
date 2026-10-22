"""
Scale-normalized residual of the physical radial equation, Eq. (93).
R'' comes from differentiating the local expansion, rather than substituting
the equation being tested.
"""
function radial_residual(sol, branch, r)
    y, d, d2 = radial(sol, branch, r)
    p = sol.mode
    terms = (delta(p, r) * d2, 2 * (p.s + 1) * (r - 1) * d, -potential(p, r) * y)
    abs(sum(terms)) / max(maximum(abs.(terms)), floatmin(typeof(real(y))))
end

"""
Angular residual from independently differentiated Jacobi bases. Accepts the
pointwise precision controls of `spheroidal`; a guarded evaluation also uses its
refined eigenvalue. The second derivative is not replaced by the equation's RHS.
"""
function angular_residual(mode::AngularMode, x::Real; kwargs...)
    abs(x) < 1 || throw(DomainError(x, "requires an interior point"))
    T = promote_type(typeof(real(mode.c)), typeof(float(x)))
    point = protected_angular_data(mode, x, 2; kwargs...)
    angular_residual_from_point(point, T)
end

function angular_residual_from_point(point, ::Type{T}) where {T}
    if point.guarded
        return with_bigfloat_precision(point.bits) do
            angular_residual_terms(point, T)
        end
    end
    angular_residual_terms(point, T)
end

function angular_residual_terms(point, ::Type{T}) where {T}
    mode, x = point.mode, point.x
    s, m, c, A = mode.s, mode.m, mode.c, mode.A
    # All three values come from independently differentiated spherical bases,
    # including when their coefficients required a high-precision correction.
    y, d, d2 = point.values
    terms = (
        (1 - x * x) * d2,
        -2x * d,
        ((c * x) ^ 2 - 2c * s * x + s + A - (m + s * x) ^ 2 / (1 - x * x)) * y,
    )
    T(abs(sum(terms)) / max(maximum(abs.(terms)), floatmin(typeof(real(y)))))
end

"""Abel invariant Δ^(s+1)(Rin*Rup'−Rin'*Rup), with derivatives in r."""
function wronskian(sol, r; normalization = :paper)
    a = radial(sol, :in, r; normalization)
    b = radial(sol, :up, r; normalization)
    delta(sol.mode, r) ^ (sol.mode.s + 1) * (a[1] * b[2] - a[2] * b[1])
end

"""Relative difference between the local Wronskian and its amplitude identity."""
function wronskian_deviation(sol, r)
    W = wronskian(sol, r)
    a = amplitudes(sol)
    abs(W - 2im * sol.mode.omega * a.Binc * a.Ctrans) / max(abs(W), floatmin(typeof(real(W))))
end

"""
Cancellation condition number of the Wronskian evaluation at r.

`eps(T)*wronskian_condition(sol,r)` estimates its roundoff floor, not solution
error. A large value can explain a noisy Wronskian without certifying an
unresolved small reflection coefficient.
"""
function wronskian_condition(sol, r)
    a = radial(sol, :in, r)
    b = radial(sol, :up, r)
    t1 = a[1] * b[2]
    t2 = a[2] * b[1]
    abs(t1 - t2) == 0 ? oftype(real(t1), Inf) : (abs(t1) + abs(t2)) / abs(t1 - t2)
end

"""
Green kernel for L_r G(r,r')=delta(r-r'), with the radial operator in Eq. (2).
The factor Delta(r')^s is included; integrate this kernel against T(r') dr'.
"""
function green_function(sol, r, rprime)
    a = radial(sol, :in, min(r, rprime))[1]
    b = radial(sol, :up, max(r, rprime))[1]
    amp = amplitudes(sol)
    W = 2im * sol.mode.omega * amp.Binc * amp.Ctrans
    iszero(W) && throw(ConvergenceError("Green function pole: zero Wronskian"))
    delta(sol.mode, rprime) ^ sol.mode.s * a * b / W
end

"""
Boundary determinant for R=Hin+rho_h*Hout at the horizon and
R=Iout+rho_inf*Iin at infinity. Reflection coefficients use physical unit bases.
Zero reflection gives the usual QNM condition.
"""
function boundary_determinant(sol; rho_h = 0, rho_inf = 0)
    p = sol.mode
    x = sol.connection_point
    h1, h2, i1, i2 = normalization_factors(p)
    a, b, c, d = sol.connection_states
    left = ntuple(j -> a[j] / h1 + rho_h * b[j] / h2, 2)
    right = ntuple(j -> d[j] / i2 + rho_inf * c[j] / i1, 2)
    iota(p, complex(x)) * (left[1] * right[2] - left[2] * right[1])
end

"""Complex secant root finder for standard or modified boundary conditions."""
function find_mode(
    s,
    l,
    m,
    a,
    guess;
    second = guess * (1 + 1e-3) + 1e-4im,
    rho_h = 0,
    rho_inf = 0,
    tol = 1e-9,
    maxiter = 40,
    solver_kwargs...,
)
    z0 = complex(guess)
    z1 = complex(second)
    f(z) = boundary_determinant(solve_radial(s, l, m, a, z; solver_kwargs...); rho_h, rho_inf)
    f0 = f(z0)
    f1 = f(z1)
    for n = 1:maxiter
        iszero(f1 - f0) && throw(ConvergenceError("mode secant iteration stagnated"))
        z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
        f2 = f(z2)
        if abs(z2 - z1) < tol * max(1, abs(z2)) && abs(f2) < sqrt(tol)
            return (omega = z2, residual = abs(f2), iterations = n)
        end
        z0, z1 = z1, z2
        f0, f1 = f1, f2
    end
    throw(ConvergenceError("mode search did not converge after $maxiter iterations"))
end
