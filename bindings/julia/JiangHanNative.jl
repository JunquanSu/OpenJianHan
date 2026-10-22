"""
Optional Julia interface to the independent C++/Rust C ABI.

Load with `include("bindings/julia/JiangHanNative.jl")` in this project's Julia
environment. Public values use Float64; protected complex frequencies use
internal guard precision. Use JiangHan itself for user-selected BigFloat/MST.
See `docs/native_interfaces.md` for usage and memory-layout contracts.
"""
module JiangHanNative

using Libdl
import JiangHan

export NativeLibrary,
    NativeSolution,
    solve_native,
    evaluate,
    evaluate!,
    amplitudes,
    diagnostics,
    derivatives,
    close,
    separation_constant,
    connections,
    connection_condition,
    boundary_determinant,
    find_mode,
    wronskian,
    green_function

"""
    NativeLibrary(backend=:cpp; path=nothing)

Load `:cpp` or `:rust` and resolve its C ABI symbols. Supply `path` to select a
debug build. The library stays loaded for the process lifetime so solution
finalizers can safely run during shutdown.
"""
struct NativeLibrary
    handle::Ptr{Cvoid}
    backend::Symbol
    create::Ptr{Cvoid}
    destroy::Ptr{Cvoid}
    last_error::Ptr{Cvoid}
    eval::Ptr{Cvoid}
    batch::Ptr{Cvoid}
    amps::Ptr{Cvoid}
    diag::Ptr{Cvoid}
    derivs::Ptr{Cvoid}
    angular::Ptr{Cvoid}
    connections::Ptr{Cvoid}
    condition::Ptr{Cvoid}
    determinant::Ptr{Cvoid}
    green::Ptr{Cvoid}
    version::String
end

function NativeLibrary(backend::Symbol = :cpp; path = nothing)
    backend in (:cpp, :rust) || throw(ArgumentError("backend must be :cpp or :rust"))
    file = if isnothing(path)
        joinpath(@__DIR__, "..", "..", "native", "build", "libjianghan_$(backend).$(Libdl.dlext)")
    else
        path
    end
    handle = Libdl.dlopen(file)
    symbol(name) = Libdl.dlsym(handle, name)
    # Keep libraries loaded for process lifetime: finalizers can run at shutdown.
    NativeLibrary(
        handle,
        backend,
        symbol(:jh_create),
        symbol(:jh_destroy),
        symbol(:jh_last_error),
        symbol(:jh_eval),
        symbol(:jh_eval_batch),
        symbol(:jh_amplitudes),
        symbol(:jh_diagnostics),
        symbol(:jh_derivatives),
        symbol(:jh_separation_constant),
        symbol(:jh_connections),
        symbol(:jh_connection_condition),
        symbol(:jh_boundary_determinant),
        Libdl.dlsym_e(handle, :jh_green_function),
        unsafe_string(ccall(symbol(:jh_version), Cstring, ())),
    )
end

"""
Own a native solution and retain its library and physical mode.

Call `close` explicitly, preferably in a `finally` block. A finalizer also
releases abandoned handles. Read-only queries can share a solution, but each
query needs a separate output buffer and must not race `close`.
"""
mutable struct NativeSolution
    library::NativeLibrary
    handle::Ptr{Cvoid}
    mode::JiangHan.TeukolskyMode{Float64}
end

# Read the thread-local native error before another ABI call can replace it.
function check_status(lib, code)
    iszero(code) || error(unsafe_string(ccall(lib.last_error, Cstring, ())))
    nothing
end

function require_open_handle(sol)
    sol.handle != C_NULL || throw(ArgumentError("native solution has been closed"))
    sol.handle
end

function Base.close(sol::NativeSolution)
    if sol.handle != C_NULL
        # Retain the owner across every borrowing ABI call, including destruction.
        # Otherwise its finalizer could run while only the raw pointer is in use.
        GC.@preserve sol ccall(sol.library.destroy, Cvoid, (Ptr{Cvoid},), sol.handle)
        sol.handle = C_NULL
    end
    nothing
end

"""
    solve_native(lib, mode::TeukolskyMode{Float64}; tol=1e-13, order=40)
    solve_native(lib, s, l, m, a, omega; lambda=nothing, kwargs...)

Construct a Float64 radial solution with mandatory Cauchy–Riemann checks.
Supplying a precomputed `mode` or `lambda` skips angular initialization.
`tol` controls local numerical acceptance, not a global relative error bound.
"""
function solve_native(
    lib::NativeLibrary,
    mode::JiangHan.TeukolskyMode{Float64};
    tol = 1e-13,
    order = 40,
)
    handle = ccall(
        lib.create,
        Ptr{Cvoid},
        (Cint, Cint, Cint, Cdouble, Cdouble, Cdouble, Cdouble, Cdouble, Cdouble, Cint),
        mode.s,
        mode.l,
        mode.m,
        mode.a,
        real(mode.omega),
        imag(mode.omega),
        real(mode.lambda),
        imag(mode.lambda),
        tol,
        order,
    )
    handle == C_NULL && check_status(lib, 1)
    sol = NativeSolution(lib, handle, mode)
    finalizer(close, sol)
    sol
end

function solve_native(lib::NativeLibrary, s, l, m, a, omega; lambda = nothing, kwargs...)
    λ = isnothing(lambda) ? separation_constant(lib, s, l, m, a * omega) : lambda
    solve_native(
        lib,
        JiangHan.TeukolskyMode(s, l, m, Float64(a), ComplexF64(omega); lambda = λ);
        kwargs...,
    )
end

"""Compute the native angular separation constant at spheroidicity `c = a*omega`."""
function separation_constant(lib::NativeLibrary, s, l, m, c; tol = 2.3e-14)
    out = Ref{ComplexF64}()
    check_status(
        lib,
        ccall(
            lib.angular,
            Cint,
            (Cint, Cint, Cint, Cdouble, Cdouble, Cdouble, Ref{ComplexF64}),
            s,
            l,
            m,
            real(c),
            imag(c),
            tol,
            out,
        ),
    )
    out[]
end

function normalization_code(normalization)
    normalization in (:paper, :unit) ||
        throw(ArgumentError("normalization must be :paper or :unit"))
    Cint(normalization == :unit)
end

"""
    evaluate(sol, r; normalization=:paper)

Return `(Rin, Rin', Rin'', Rup, Rup', Rup'')` as a small tuple, with derivatives
in physical radius `r`. `:paper` uses unit leading P-series coefficients;
`:unit` gives each physical solution a unit transmission amplitude.
"""
function evaluate(sol::NativeSolution, r::Real; normalization = :paper)
    handle = require_open_handle(sol)
    unit = normalization_code(normalization)
    out = Ref{NTuple{6, ComplexF64}}()
    GC.@preserve sol check_status(
        sol.library,
        ccall(
            sol.library.eval,
            Cint,
            (Ptr{Cvoid}, Cdouble, Cint, Ref{NTuple{6, ComplexF64}}),
            handle,
            r,
            unit,
            out,
        ),
    )
    out[]
end

"""
    evaluate!(out::Matrix{ComplexF64}, sol, radii::Vector{Float64}; normalization=:paper)

Write six outputs per column to a `6 × length(radii)` matrix. This column-major
layout matches Python's contiguous `(length(radii), 6)` buffer byte for byte.
Input and output must not overlap. Reuse `out` to avoid repeated allocation.
"""
function evaluate!(
    out::Matrix{ComplexF64},
    sol::NativeSolution,
    radii::Vector{Float64};
    normalization = :paper,
)
    size(out) == (6, length(radii)) ||
        throw(DimensionMismatch("out must have size (6,length(radii))"))
    Base.mightalias(out, radii) && throw(ArgumentError("input/output buffers must not overlap"))
    GC.@preserve sol check_status(
        sol.library,
        ccall(
            sol.library.batch,
            Cint,
            (Ptr{Cvoid}, Ptr{Cdouble}, Csize_t, Cint, Ptr{ComplexF64}),
            require_open_handle(sol),
            radii,
            length(radii),
            normalization_code(normalization),
            out,
        ),
    )
    out
end
evaluate(sol::NativeSolution, radii::AbstractVector; kwargs...) =
    evaluate!(Matrix{ComplexF64}(undef, 6, length(radii)), sol, Float64.(radii); kwargs...)

"""Return the named scattering amplitudes Binc, Bref, Btrans, Cinc, Cref, Ctrans."""
function amplitudes(sol::NativeSolution; normalization = :paper)
    out = Ref{NTuple{6, ComplexF64}}()
    GC.@preserve sol check_status(
        sol.library,
        ccall(
            sol.library.amps,
            Cint,
            (Ptr{Cvoid}, Cint, Ref{NTuple{6, ComplexF64}}),
            require_open_handle(sol),
            normalization_code(normalization),
            out,
        ),
    )
    NamedTuple{(:Binc, :Bref, :Btrans, :Cinc, :Cref, :Ctrans)}(out[])
end
"""
Return construction CR statistics and accepted Taylor/WKB patch counts.

`cr_max_acceptance_ratio <= 1` is required. Temporary continuation during a
query also checks CR without modifying these shared construction statistics.
"""
function diagnostics(sol::NativeSolution)
    out = Ref{NTuple{6, Float64}}()
    GC.@preserve sol check_status(
        sol.library,
        ccall(
            sol.library.diag,
            Cint,
            (Ptr{Cvoid}, Ref{NTuple{6, Float64}}),
            require_open_handle(sol),
            out,
        ),
    )
    NamedTuple{(
        :cr_checks,
        :cr_max_residual,
        :cr_max_acceptance_ratio,
        :taylor_patches,
        :wkb_patches,
        :cr_tolerance,
    )}(
        out[],
    )
end
"""Return r derivatives of orders `0:n` for `branch=:in` or `:up`; `0 <= n <= 100`."""
function derivatives(
    sol::NativeSolution,
    branch::Symbol,
    r::Real,
    n::Integer = 2;
    normalization = :paper,
)
    branch in (:in, :up) && 0 <= n <= 100 ||
        throw(ArgumentError("branch must be :in/:up and 0 <= n <= 100"))
    out = Vector{ComplexF64}(undef, n + 1)
    GC.@preserve sol check_status(
        sol.library,
        ccall(
            sol.library.derivs,
            Cint,
            (Ptr{Cvoid}, Cint, Cdouble, Cint, Cint, Ptr{ComplexF64}),
            require_open_handle(sol),
            branch == :up,
            r,
            n,
            normalization_code(normalization),
            out,
        ),
    )
    out
end
"""Return coefficients connecting the horizon and infinity basis pairs."""
function connections(sol::NativeSolution)
    out = Ref{NTuple{4, ComplexF64}}()
    GC.@preserve sol check_status(
        sol.library,
        ccall(
            sol.library.connections,
            Cint,
            (Ptr{Cvoid}, Ref{NTuple{4, ComplexF64}}),
            require_open_handle(sol),
            out,
        ),
    )
    NamedTuple{(:infinity_in, :infinity_out, :horizon_in, :horizon_out)}(out[])
end
"""
Return cancellation estimates for the four matching determinants.
Large values flag small amplitudes whose relative accuracy may be unresolved.
"""
function connection_condition(sol::NativeSolution)
    out = Ref{NTuple{4, Float64}}()
    GC.@preserve sol check_status(
        sol.library,
        ccall(
            sol.library.condition,
            Cint,
            (Ptr{Cvoid}, Ref{NTuple{4, Float64}}),
            require_open_handle(sol),
            out,
        ),
    )
    NamedTuple{(:infinity_in, :infinity_out, :horizon_in, :horizon_out)}(out[])
end
"""Evaluate the modified-boundary determinant; its zeros define mode candidates."""
function boundary_determinant(sol::NativeSolution; rho_h = 0, rho_inf = 0)
    out = Ref{ComplexF64}()
    GC.@preserve sol check_status(
        sol.library,
        ccall(
            sol.library.determinant,
            Cint,
            (Ptr{Cvoid}, Cdouble, Cdouble, Cdouble, Cdouble, Ref{ComplexF64}),
            require_open_handle(sol),
            real(rho_h),
            imag(rho_h),
            real(rho_inf),
            imag(rho_inf),
            out,
        ),
    )
    out[]
end
native_lateral_frequency(omega) =
    !iszero(real(omega)) &&
    !iszero(imag(omega)) &&
    (abs(real(omega)) <= abs(imag(omega)) / 4 || abs(omega) < 0.01)

function scaled_native_ratio(numerators, denominators = ())
    mantissa = 1.0 + 0im
    exponent = 0
    for (values, inverse) in ((denominators, true), (numerators, false))
        for value in values
            value = ComplexF64(value)
            scale = max(abs(real(value)), abs(imag(value)))
            isfinite(scale) || error("nonfinite Green-function factor")
            if iszero(scale)
                inverse && error("Green function pole")
                return 0.0 + 0im
            end
            _, shift = frexp(scale)
            normalized = complex(ldexp(real(value), -shift), ldexp(imag(value), -shift))
            mantissa = inverse ? mantissa / normalized : mantissa * normalized
            exponent += inverse ? -shift : shift
            _, shift = frexp(max(abs(real(mantissa)), abs(imag(mantissa))))
            mantissa = complex(ldexp(real(mantissa), -shift), ldexp(imag(mantissa), -shift))
            exponent += shift
        end
    end
    result = complex(ldexp(real(mantissa), exponent), ldexp(imag(mantissa), exponent))
    scale = max(abs(real(result)), abs(imag(result)))
    isfinite(result) && scale > 0 && eps(scale) <= 1e-13 * scale ||
        error("physical result cannot meet Float64 output precision")
    result
end

"""Abel Wronskian, using the validated native determinant near imaginary banks."""
function wronskian(sol::NativeSolution, r)
    p = sol.mode
    isfinite(r) && r > 1 + p.kappa || throw(DomainError(r, "requires finite r > rplus"))
    if native_lateral_frequency(p.omega)
        rp = 1 + p.kappa
        phase = -p.m * p.a / (2rp) * (2log(p.kappa) + rp)
        return scaled_native_ratio((
            (2p.kappa) ^ (6p.s + 2),
            -cis(phase),
            boundary_determinant(sol),
        ))
    end
    ri, di, _, ru, du, _ = evaluate(sol, r)
    delta = (r - 1 - p.kappa) * (r - 1 + p.kappa)
    delta ^ (p.s + 1) * (ri * du - di * ru)
end

"""Evaluate the radial Green function normalized by the Abel Wronskian."""
function green_function(sol::NativeSolution, r, rprime)
    if sol.library.green != C_NULL
        out = Ref{ComplexF64}()
        GC.@preserve sol check_status(
            sol.library,
            ccall(
                sol.library.green,
                Cint,
                (Ptr{Cvoid}, Cdouble, Cdouble, Ref{ComplexF64}),
                require_open_handle(sol),
                r,
                rprime,
                out,
            ),
        )
        return out[]
    end
    if native_lateral_frequency(sol.mode.omega)
        w = wronskian(sol, min(r, rprime))
        delta = (rprime - 1 - sol.mode.kappa) * (rprime - 1 + sol.mode.kappa)
        return scaled_native_ratio(
            (
                delta ^ sol.mode.s,
                evaluate(sol, min(r, rprime))[1],
                evaluate(sol, max(r, rprime))[4],
            ),
            (w,),
        )
    end
    amp = amplitudes(sol)
    wronskian = 2im * sol.mode.omega * amp.Binc * amp.Ctrans
    iszero(wronskian) && error("Green function pole")
    delta = (rprime - 1 - sol.mode.kappa) * (rprime - 1 + sol.mode.kappa)
    delta ^ sol.mode.s * evaluate(sol, min(r, rprime))[1] * evaluate(sol, max(r, rprime))[4] /
    wronskian
end

"""
Search for a boundary-determinant zero by complex secant iteration.
Each trial constructs and closes a native solution, including its angular solve.
"""
function find_mode(
    lib::NativeLibrary,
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
    kwargs...,
)
    function objective(z)
        sol = solve_native(lib, s, l, m, a, z; kwargs...)
        try
            boundary_determinant(sol; rho_h, rho_inf)
        finally
            close(sol)
        end
    end

    z0, z1 = complex(guess), complex(second)
    f0, f1 = objective(z0), objective(z1)
    for iteration = 1:maxiter
        iszero(f1 - f0) && error("mode secant iteration stagnated")
        z2 = z1 - f1 * (z1 - z0) / (f1 - f0)
        f2 = objective(z2)
        if abs(z2 - z1) < tol * max(1, abs(z2)) && abs(f2) < sqrt(tol)
            return (omega = z2, residual = abs(f2), iterations = iteration)
        end
        z0, z1, f0, f1 = z1, z2, f1, f2
    end
    error("mode search did not converge")
end

end
