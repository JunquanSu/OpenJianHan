"""Optional Julia interface to the independent C++/Rust C ABI."""
module JiangHanNative
using Libdl
import JiangHan
export NativeLibrary, NativeSolution, solve_native, evaluate, evaluate!,
       amplitudes, diagnostics, derivatives, close, separation_constant,
       connections, connection_condition, boundary_determinant, find_mode, green_function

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
    version::String
end

function NativeLibrary(backend::Symbol=:cpp;path=nothing)
    backend in (:cpp,:rust) || throw(ArgumentError("backend must be :cpp or :rust"))
    file=isnothing(path) ? joinpath(@__DIR__,"..","..","native","build",
                                   "libjianghan_$(backend).$(Libdl.dlext)") : path
    h=Libdl.dlopen(file)
    f(name)=Libdl.dlsym(h,name)
    # Keep libraries loaded for process lifetime: finalizers can run at shutdown.
    NativeLibrary(h,backend,f(:jh_create),f(:jh_destroy),f(:jh_last_error),
        f(:jh_eval),f(:jh_eval_batch),f(:jh_amplitudes),f(:jh_diagnostics),
        f(:jh_derivatives),f(:jh_separation_constant),f(:jh_connections),
        f(:jh_connection_condition),f(:jh_boundary_determinant),
        unsafe_string(ccall(f(:jh_version),Cstring,())))
end

mutable struct NativeSolution
    library::NativeLibrary
    handle::Ptr{Cvoid}
    mode::JiangHan.TeukolskyMode{Float64}
end
function check(lib,code)
    iszero(code) || error(unsafe_string(ccall(lib.last_error,Cstring,())))
    nothing
end
function alive(sol)
    sol.handle!=C_NULL || throw(ArgumentError("native solution has been closed"))
    sol.handle
end
function Base.close(sol::NativeSolution)
    if sol.handle!=C_NULL
        GC.@preserve sol ccall(sol.library.destroy,Cvoid,(Ptr{Cvoid},),sol.handle)
        sol.handle=C_NULL
    end
    nothing
end

"""Construct with a precomputed mode, excluding angular work from radial timing."""
function solve_native(lib::NativeLibrary,p::JiangHan.TeukolskyMode{Float64};
                      tol=1e-13,order=40)
    h=ccall(lib.create,Ptr{Cvoid},
        (Cint,Cint,Cint,Cdouble,Cdouble,Cdouble,Cdouble,Cdouble,Cdouble,Cint),
        p.s,p.l,p.m,p.a,real(p.omega),imag(p.omega),real(p.lambda),imag(p.lambda),tol,order)
    h==C_NULL && check(lib,1)
    sol=NativeSolution(lib,h,p)
    finalizer(close,sol)
    sol
end
function solve_native(lib::NativeLibrary,s,l,m,a,omega;lambda=nothing,kwargs...)
    λ=isnothing(lambda) ? separation_constant(lib,s,l,m,a*omega) : lambda
    solve_native(lib,JiangHan.TeukolskyMode(s,l,m,Float64(a),ComplexF64(omega);lambda=λ);kwargs...)
end
function separation_constant(lib::NativeLibrary,s,l,m,c;tol=2.3e-14)
    out=Ref{ComplexF64}()
    check(lib,ccall(lib.angular,Cint,
        (Cint,Cint,Cint,Cdouble,Cdouble,Cdouble,Ref{ComplexF64}),
        s,l,m,real(c),imag(c),tol,out))
    out[]
end
function unit_code(normalization)
    normalization in (:paper,:unit) || throw(ArgumentError("normalization must be :paper or :unit"))
    Cint(normalization==:unit)
end

"""Return (Rin,Rin',Rin'',Rup,Rup',Rup'') as an allocation-free small tuple."""
function evaluate(sol::NativeSolution,r::Real;normalization=:paper)
    h=alive(sol); u=unit_code(normalization)
    out=Ref{NTuple{6,ComplexF64}}()
    GC.@preserve sol check(sol.library,ccall(sol.library.eval,Cint,
        (Ptr{Cvoid},Cdouble,Cint,Ref{NTuple{6,ComplexF64}}),h,r,u,out))
    out[]
end

"""Write six outputs per column to a 6×length(rs) contiguous complex matrix."""
function evaluate!(out::Matrix{ComplexF64},sol::NativeSolution,rs::Vector{Float64};
                   normalization=:paper)
    size(out)==(6,length(rs)) || throw(DimensionMismatch("out must have size (6,length(rs))"))
    Base.mightalias(out,rs) && throw(ArgumentError("input/output buffers must not overlap"))
    GC.@preserve sol check(sol.library,ccall(sol.library.batch,Cint,
        (Ptr{Cvoid},Ptr{Cdouble},Csize_t,Cint,Ptr{ComplexF64}),
        alive(sol),rs,length(rs),unit_code(normalization),out))
    out
end
evaluate(sol::NativeSolution,rs::AbstractVector;kwargs...)=
    evaluate!(Matrix{ComplexF64}(undef,6,length(rs)),sol,Float64.(rs);kwargs...)

function amplitudes(sol::NativeSolution;normalization=:paper)
    out=Ref{NTuple{6,ComplexF64}}()
    GC.@preserve sol check(sol.library,ccall(sol.library.amps,Cint,
        (Ptr{Cvoid},Cint,Ref{NTuple{6,ComplexF64}}),alive(sol),unit_code(normalization),out))
    NamedTuple{(:Binc,:Bref,:Btrans,:Cinc,:Cref,:Ctrans)}(out[])
end
function diagnostics(sol::NativeSolution)
    out=Ref{NTuple{6,Float64}}()
    GC.@preserve sol check(sol.library,ccall(sol.library.diag,Cint,
        (Ptr{Cvoid},Ref{NTuple{6,Float64}}),alive(sol),out))
    NamedTuple{(:cr_checks,:cr_max_residual,:cr_max_acceptance_ratio,
               :taylor_patches,:wkb_patches,:cr_tolerance)}(out[])
end
function derivatives(sol::NativeSolution,branch::Symbol,r::Real,n::Integer=2;
                     normalization=:paper)
    branch in (:in,:up) && 0<=n<=100 || throw(ArgumentError("branch must be :in/:up and 0 <= n <= 100"))
    out=Vector{ComplexF64}(undef,n+1)
    GC.@preserve sol check(sol.library,ccall(sol.library.derivs,Cint,
        (Ptr{Cvoid},Cint,Cdouble,Cint,Cint,Ptr{ComplexF64}),
        alive(sol),branch==:up,r,n,unit_code(normalization),out))
    out
end
function connections(sol::NativeSolution)
    out=Ref{NTuple{4,ComplexF64}}()
    GC.@preserve sol check(sol.library,ccall(sol.library.connections,Cint,
        (Ptr{Cvoid},Ref{NTuple{4,ComplexF64}}),alive(sol),out))
    NamedTuple{(:infinity_in,:infinity_out,:horizon_in,:horizon_out)}(out[])
end
function connection_condition(sol::NativeSolution)
    out=Ref{NTuple{4,Float64}}()
    GC.@preserve sol check(sol.library,ccall(sol.library.condition,Cint,
        (Ptr{Cvoid},Ref{NTuple{4,Float64}}),alive(sol),out))
    NamedTuple{(:infinity_in,:infinity_out,:horizon_in,:horizon_out)}(out[])
end
function boundary_determinant(sol::NativeSolution;rho_h=0,rho_inf=0)
    out=Ref{ComplexF64}()
    GC.@preserve sol check(sol.library,ccall(sol.library.determinant,Cint,
        (Ptr{Cvoid},Cdouble,Cdouble,Cdouble,Cdouble,Ref{ComplexF64}),
        alive(sol),real(rho_h),imag(rho_h),real(rho_inf),imag(rho_inf),out))
    out[]
end
function green_function(sol::NativeSolution,r,rprime)
    amp=amplitudes(sol); w=2im*sol.mode.omega*amp.Binc*amp.Ctrans
    iszero(w) && error("Green function pole")
    delta=(rprime-1-sol.mode.kappa)*(rprime-1+sol.mode.kappa)
    delta^sol.mode.s*evaluate(sol,min(r,rprime))[1]*evaluate(sol,max(r,rprime))[4]/w
end
function find_mode(lib::NativeLibrary,s,l,m,a,guess;second=guess*(1+1e-3)+1e-4im,
                   rho_h=0,rho_inf=0,tol=1e-9,maxiter=40,kwargs...)
    function f(z)
        sol=solve_native(lib,s,l,m,a,z;kwargs...)
        try
            boundary_determinant(sol;rho_h,rho_inf)
        finally
            close(sol)
        end
    end
    z0,z1=complex(guess),complex(second); f0,f1=f(z0),f(z1)
    for n in 1:maxiter
        iszero(f1-f0) && error("mode secant iteration stagnated")
        z2=z1-f1*(z1-z0)/(f1-f0); f2=f(z2)
        if abs(z2-z1)<tol*max(1,abs(z2)) && abs(f2)<sqrt(tol)
            return (omega=z2,residual=abs(f2),iterations=n)
        end
        z0,z1,f0,f1=z1,z2,f1,f2
    end
    error("mode search did not converge")
end
end
