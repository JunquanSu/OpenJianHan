"""Subextremal Kerr mode in units G=c=M=1. `lambda` may be supplied explicitly."""
struct TeukolskyMode{T<:AbstractFloat}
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
function TeukolskyMode(s::Integer,l::Integer,m::Integer,a::Real,omega::Number;
                      lambda=nothing,angular_tol=nothing)
    check_indices(s,l,m)
    T=promote_type(typeof(float(a)),typeof(float(real(omega))))
    a=T(a); ω=Complex{T}(omega)
    isfinite(a) && abs(a)<1 || throw(DomainError(a,"requires subextremal |a| < 1"))
    isfinite(ω) && !iszero(ω) || throw(DomainError(ω,"requires finite nonzero omega"))
    κ=sqrt((1-a)*(1+a)); ε=2ω; τ=(ε-m*a)/κ
    abs(ε+τ)>32eps(T)*max(one(T),abs(ε),abs(τ)) ||
        throw(DomainError(ω,"synchronous frequency omega=m*a/(2*rplus) requires a logarithmic solution"))
    λ=isnothing(lambda) ? separation_constant(s,l,m,a*ω;tol=angular_tol) : Complex{T}(lambda)
    isfinite(λ) || throw(ArgumentError("lambda must be finite"))
    TeukolskyMode{T}(s,l,m,a,ω,λ,κ,ε,τ)
end
horizon_radii(p::TeukolskyMode)=(1+p.kappa,1-p.kappa)
xcoordinate(p::TeukolskyMode,r)=(1+p.kappa-r)/(2p.kappa)
rcoordinate(p::TeukolskyMode,x)=1+p.kappa-2p.kappa*x
function tortoise(p::TeukolskyMode,r::Real)
    rp,rm=horizon_radii(p)
    r>rp || throw(DomainError(r,"requires r > rplus"))
    r+rp/p.kappa*log((r-rp)/2)-rm/p.kappa*log((r-rm)/2)
end
delta(p,r)=(r-1-p.kappa)*(r-1+p.kappa)
function potential(p::TeukolskyMode,r)
    K=(r*r+p.a*p.a)*p.omega-p.m*p.a
    p.lambda-4im*p.s*p.omega*r-(K*K-2im*p.s*(r-1)*K)/delta(p,r)
end

function p_equation(p)
    s,ε,κ,τ,λ=p.s,p.epsilon,p.kappa,p.tau,p.lambda
    b= [1-s-im*(ε+τ), -2*(1-im*ε*κ-im*τ), -2im*ε*κ]
    c= [λ-ε^2+im*ε*κ*(1-2s)+s*(s+1)+τ*(im+τ),
        2ε*κ*(-im+im*s+ε-τ)]
    b,c
end

struct LocalSeries{T<:AbstractFloat}
    kind::Symbol
    coefficients::Vector{Complex{T}}
    exponent::Complex{T}
    exponential::Complex{T}
    radius::T
    residual::T
end

function horizon_series(p::TeukolskyMode{T},branch::Symbol=:in;
                        order=32,tol=T(1e-14)) where T
    branch in (:in,:out) || throw(ArgumentError("branch must be :in or :out"))
    order>=4 && tol>0 || throw(ArgumentError("order >= 4 and tol > 0 required"))
    b,c=p_equation(p); ρ=branch==:in ? zero(p.omega) : 1-b[1]
    a=zeros(Complex{T},order+1); a[1]=1
    for n in 1:order
        u=n+ρ-1
        v=(-u*(u-1)+b[2]*u+c[1])*a[n]
        n>=2 && (v+=(b[3]*(u-1)+c[2])*a[n-1])
        den=(n+ρ)*(n+ρ-1+b[1])
        iszero(den) && throw(ConvergenceError("resonant Frobenius recurrence"))
        a[n+1]=-v/den
    end
    rad=T(0.6)
    for n in order-3:order
        !iszero(a[n+1]) && (rad=min(rad,(tol/abs(a[n+1]))^(one(T)/n)))
    end
    LocalSeries{T}(:horizon,a,ρ,zero(ρ),T(0.8)*rad,zero(T))
end

function infinity_coefficients(p,branch,N)
    branch in (:in,:out) || throw(ArgumentError("branch must be :in or :out"))
    b,c=p_equation(p)
    σ=branch==:in ? zero(p.omega) : -2im*p.epsilon*p.kappa
    ρ=branch==:in ? -im*p.epsilon+p.s+im*p.tau-1 :
                    im*p.epsilon-p.s+im*p.tau-1
    B2=b[3]-2σ; B1=b[2]+2σ-2ρ; B0=b[1]+2ρ
    C0=2σ*ρ-ρ*(ρ-1)+b[1]*σ+b[2]*ρ+c[1]
    Cm=ρ*(ρ-1+b[1])
    a=zeros(typeof(p.omega),N+1); a[1]=1
    for n in 1:N
        v=(-(n-1)*n-(n-1)*B1+C0)*a[n]
        n>=2 && (v+=((n-2)*(n-1)-(n-2)*B0+Cm)*a[n-1])
        a[n+1]=v/(n*B2)
    end
    a,ρ,σ,(B0,B1,B2,Cm,C0)
end

function infinity_residual(a,x,co)
    v,d,d2=series_value(a,inv(x))
    d2=d2/x^4+2d/x^3; d=-d/x^2
    b0,b1,b2,cm,c0=co
    terms=(x*(1-x)*d2,(b0+b1*x+b2*x*x)*d,(c0+cm/x)*v)
    abs(sum(terms))/max(maximum(abs.(terms)),floatmin(typeof(real(x))))
end

"""Optimal inverse-power truncation with the independent Appendix D residual check."""
function infinity_series(p::TeukolskyMode{T},branch::Symbol=:out;
                         max_order=180,tol=T(1e-14)) where T
    max_order>=12 && tol>0 || throw(ArgumentError("max_order >= 12 and tol > 0 required"))
    all,ρ,σ,co=infinity_coefficients(p,branch,max_order)
    best=T(Inf); N=12
    for n in 12:max_order
        aa=abs(all[n+1])
        isfinite(aa) || break
        iszero(aa) && continue
        r=exp((log(aa)-log(tol))/n)
        if r<best
            best=r; N=n
        end
    end
    isfinite(best) || throw(ConvergenceError("no finite infinity truncation found"))
    a=all[1:N+1]; rad=max(T(2),T(1.15)*best)
    residual=T(Inf)
    for _ in 1:100
        residual=infinity_residual(a,complex(-rad),co)
        residual<max(tol,T(50)*eps(T)) && break
        rad*=T(1.1)
    end
    residual<max(tol,T(50)*eps(T)) ||
        throw(ConvergenceError("infinity residual check failed"))
    LocalSeries{T}(:infinity,a,ρ,σ,rad,residual)
end

function series_value(a::LocalSeries,x)
    if a.kind==:horizon
        v,d,d2=series_value(a.coefficients,x)
    else
        v,d,d2=series_value(a.coefficients,inv(x))
        d2=d2/x^4+2d/x^3; d=-d/x^2
    end
    pref=phase_prefactor(a.exponential,a.exponent,zero(a.exponent),x)
    L=a.exponential+a.exponent/x
    (pref*v,pref*(d+L*v),pref*(d2+2L*d+(L*L-a.exponent/x^2)*v))
end

# Large phase errors become visible to independent CR stencils long before they
# dominate the function value. Recompute only the elementary phase in guard
# precision; retain Float64 recurrences and result storage. Double-double
# arithmetic supplies ~106 significand bits without allocating MPFR objects.
function phase_prefactor(σ,ρ,η,x)
    a=σ*x; b=ρ*log(-x); c=η*log(1-x); phase=a+b+c
    if typeof(real(phase))===Float64 &&
            max(abs(a),abs(b),abs(c))>128
        # Keep the wide-exponent safety of the original MPFR path for extreme
        # inputs; normal exterior modes use fixed-size double-double numbers.
        if !all(isfinite,(a,b,c)) || !(1e-150<abs(x)<1e150)
            return setprecision(BigFloat,128) do
                zb=Complex{BigFloat}(x)
                ComplexF64(exp(Complex{BigFloat}(σ)*zb+
                    Complex{BigFloat}(ρ)*log(-zb)+Complex{BigFloat}(η)*log(1-zb)))
            end
        end
        z=Complex{Double64}(x)
        if iszero(imag(x)) && real(x)<0
            phase_wide=Complex{Double64}(σ)*real(z)+
                Complex{Double64}(ρ)*log(-real(z))+Complex{Double64}(η)*log(1-real(z))
        else
            phase_wide=Complex{Double64}(σ)*z+
                Complex{Double64}(ρ)*log(-z)+Complex{Double64}(η)*log(1-z)
        end
        # Do not discard the low part of a large phase before taking sin/cos.
        # exp(hi)*exp(lo) uses libm while preserving the guarded argument.
        hi=ComplexF64(phase_wide)
        lo=ComplexF64(phase_wide-Complex{Double64}(hi))
        return exp(hi)*exp(lo)
    end
    exp(phase)
end

function ordinary_series(p::TeukolskyMode,x0,y,dy;order=40)
    b,c=p_equation(p)
    ode_series([x0*(1-x0),1-2x0,-one(x0)],pshift(b,x0),pshift(c,x0),y,dy,order)
end

function transformation(p,x)
    A=-p.s-im*(p.epsilon+p.tau)/2; B=im*(p.epsilon-p.tau)/2
    F=phase_prefactor(im*p.epsilon*p.kappa,A,B,x)
    L=im*p.epsilon*p.kappa+A/x-B/(1-x)
    Lp=-A/x^2-B/(1-x)^2
    F,L,Lp
end
function to_radial(p,x,state)
    F,L,Lp=transformation(p,x); y,d,d2=state
    (F*y,-F*(d+L*y)/(2p.kappa),
     F*(d2+2L*d+(L^2+Lp)*y)/(4p.kappa^2))
end
function radial_polynomials(p)
    T=typeof(p.omega)
    D=T[p.a^2,-2,1]
    K=T[p.a^2*p.omega-p.m*p.a,0,p.omega]
    A=pmul(D,D)
    B=2*(p.s+1)*pmul(T[-1,1],D)
    C=padd(padd(-pmul(T[p.lambda,-4im*p.s*p.omega],D),pmul(K,K)),
           -2im*p.s*pmul(T[-1,1],K))
    A,B,C
end

"""Physical amplitudes of the four unit-leading-coefficient local P bases."""
function normalization_factors(p)
    κ=p.kappa; rp=1+κ; ω=p.omega; s=p.s
    k=ω-p.m*p.a/(2rp)
    h_in=exp(s*log(4κ^2)+2im*k*log(κ)+im*k*rp)
    h_out=exp(-2im*k*log(κ)-im*k*rp)
    i_in=exp(log(2κ)+2im*ω*log(κ)+im*ω*rp)
    i_out=exp((2s+1)*log(2κ)-2im*ω*log(κ)-im*ω*rp)
    (h_in,h_out,i_in,i_out)
end

function iota(p,x)
    exp(2im*p.kappa*p.epsilon*x+
        (p.s-im*p.tau+im*p.epsilon+1)*log(1-x)+
        (1-p.s-im*p.tau-im*p.epsilon)*log(-x))
end
