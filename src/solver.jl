struct TaylorPatch{T<:AbstractFloat}
    center::Complex{T}
    radius::T
    coefficients::Vector{Complex{T}}
end
struct WKBPatch{T<:AbstractFloat}
    expansion::WKBLocal{T}
    radius::T
    weights::NTuple{2,Complex{T}}
end
const Patch{T}=Union{TaylorPatch{T},WKBPatch{T}}
center(p::TaylorPatch)=p.center
center(p::WKBPatch)=p.expansion.center
patch_value(mode,p::TaylorPatch,x)=series_value(p.coefficients,x-p.center)
patch_scalar(mode,p::TaylorPatch,x)=series_scalar(p.coefficients,x-p.center)
function patch_value(mode,p::WKBPatch,x;terms=length(p.expansion.corrections))
    a=wkb_basis(p.expansion,x,1;terms); b=wkb_basis(p.expansion,x,-1;terms)
    normal_to_p(mode,x,combine_states(a,b,p.weights[1],p.weights[2]))
end
physical_patch_value(mode,p::TaylorPatch,x)=to_radial(mode,x,patch_value(mode,p,x))
function physical_patch_value(mode,p::TaylorPatch,x::Real)
    if iszero(imag(p.center))
        return to_radial(mode,x,series_value(p.coefficients,x-real(p.center)))
    end
    to_radial(mode,complex(x),patch_value(mode,p,complex(x)))
end
function physical_patch_value(mode,p::WKBPatch,x)
    normal_to_radial(mode,x,wkb_weighted(p.expansion,x,p.weights))
end

struct RealPatchIndex{T}
    boundaries::Vector{T}
    at_boundary::Vector{Int}
    between_boundaries::Vector{Int}
end

# Preserve the original "first covering patch" rule, but find it in O(log n).
# Complex paths retain the general disc search. Expand interval endpoints by
# one ulp and recheck the selected disc, so rounding cannot exclude a valid hit.
function real_patch_index(path::Vector{Patch{T}}) where T
    empty_index=RealPatchIndex{T}(T[],Int[],Int[])
    T===Float64 || return empty_index
    any(p->!iszero(imag(center(p))),path) && return empty_index
    events=Tuple{T,Int,Bool}[]
    for (j,p) in enumerate(path)
        c=real(center(p))
        push!(events,(prevfloat(c-p.radius),j,true),(nextfloat(c+p.radius),j,false))
    end
    sort!(events;by=first)
    active=BitSet(); bounds=T[]; points=Int[]; intervals=Int[]
    j=1
    while j<=length(events)
        k=j
        while k<length(events) && events[k+1][1]==events[j][1]
            k+=1
        end
        for n in j:k
            events[n][3] && push!(active,events[n][2])
        end
        push!(bounds,events[j][1])
        push!(points,isempty(active) ? 0 : first(active))
        for n in j:k
            !events[n][3] && delete!(active,events[n][2])
        end
        push!(intervals,isempty(active) ? 0 : first(active))
        j=k+1
    end
    RealPatchIndex{T}(bounds,points,intervals)
end

@inline function indexed_patch(index::RealPatchIndex,x)
    k=searchsortedlast(index.boundaries,x)
    k==0 && return 0
    x==index.boundaries[k] ? index.at_boundary[k] : index.between_boundaries[k]
end

function solve2(a,b,y)
    det=a[1]*b[2]-a[2]*b[1]
    isfinite(det) && !iszero(det) || throw(ConvergenceError("singular matching basis"))
    ((y[1]*b[2]-y[2]*b[1])/det,(a[1]*y[2]-a[2]*y[1])/det)
end
function p_residual(p,x,state)
    b,c=p_equation(p); y,d,d2=state
    terms=(x*(1-x)*d2,evalpoly(x,b)*d,evalpoly(x,c)*y)
    abs(sum(terms))/max(maximum(abs.(terms)),floatmin(typeof(real(x))))
end

function cr_probe(p,x,h)
    mid=x+h/2
    # Stay off the propagation line, but do not move many e-folding lengths
    # in its imaginary direction at very high frequency.
    offset=min(abs(h)/16,inv(1+abs(p.epsilon*p.kappa)+abs(p.tau)/abs(mid)))
    mid+im*(h/abs(h))*offset
end

function continue_path(p::TeukolskyMode{T},x0,state,target;
                       tol=T(1e-13),order=40,high_frequency=true,max_steps=20000,
                       cr_tol=nothing) where T
    x=Complex{T}(x0); target=Complex{T}(target)
    y,d=Complex{T}.(state[1:2])
    patches=Patch{T}[]; accepted_wkb=0; cr_max=zero(T); cr_count=0; cr_ratio=zero(T)
    for _ in 1:max_steps
        abs(target-x)<=8eps(T)*max(one(T),abs(target)) &&
            return patches,(y,d),accepted_wkb,(checks=cr_count,max_residual=cr_max,max_acceptance_ratio=cr_ratio)
        h=(target-x)/abs(target-x)*min(abs(target-x),T(0.4)*min(abs(x),abs(1-x)))
        patch=nothing; candidate=nothing
        if high_frequency && abs(p.omega)>=5 && abs(sqrt(normal_potential(p,x))*h)>8
            w=wkb_local(p,x;order=12,degree=40)
            h=(target-x)/abs(target-x)*min(abs(h),w.radius)
            a=normal_to_p(p,x,wkb_basis(w,x,1))
            b=normal_to_p(p,x,wkb_basis(w,x,-1))
            weights=solve2(a,b,(y,d))
            wp=WKBPatch(w,T(abs(h)),weights)
            trial=patch_value(p,wp,x+h)
            lower=patch_value(p,wp,x+h;terms=length(w.corrections)-2)
            err=relative_difference(trial,lower)
            if isfinite(err) && err<tol && p_residual(p,x+h,trial)<10tol &&
                    p_residual(p,x+h/2,patch_value(p,wp,x+h/2))<10tol
                z=cr_probe(p,x,h)
                cr=check_local_analyticity(p,t->patch_value(p,wp,t),z,
                    patch_value(p,wp,z),abs(h)/4;tol=cr_tol)
                if cr.passed
                    patch=wp; candidate=trial; accepted_wkb+=1
                    cr_count+=1; cr_max=max(cr_max,cr.residual)
                    cr_ratio=max(cr_ratio,cr.acceptance_ratio)
                end
            end
        end
        if isnothing(patch)
            coeff=ordinary_series(p,x,y,d;order)
            for retry in 1:100
                trial=series_value(coeff,h)
                scale=max(abs(trial[1]),abs(h*trial[2]),abs(y),eps(T)*abs(d))
                # A generator would capture h, which is reassigned on retries,
                # boxing every subsequent step calculation in Julia's lowering.
                tail=zero(T)
                @inbounds for n in order-3:order
                    tail+=abs(coeff[n+1]*h^n)*max(1,n)
                end
                if isfinite(tail) && tail<=tol*scale && all(isfinite,trial)
                    tp=TaylorPatch(x,T(abs(h)),coeff)
                    z=cr_probe(p,x,h)
                    cr=check_local_analyticity(p,t->patch_value(p,tp,t),z,
                        patch_value(p,tp,z),abs(h)/4;tol=cr_tol,
                        scalar=t->patch_scalar(p,tp,t))
                    if cr.passed
                        patch=tp; candidate=trial
                        cr_count+=1; cr_max=max(cr_max,cr.residual)
                        cr_ratio=max(cr_ratio,cr.acceptance_ratio)
                        break
                    end
                end
                h/=2
                abs(h)>eps(T)*max(abs(x),one(T)) ||
                    throw(ConvergenceError("Taylor continuation step underflow at x=$x"))
            end
            isnothing(patch) && throw(ConvergenceError("Taylor step could not meet tolerance"))
        end
        push!(patches,patch)
        x+=h; y,d=candidate[1:2]
    end
    throw(ConvergenceError("continuation exceeded $max_steps patches"))
end

struct RadialSolution{T<:AbstractFloat,I}
    mode::TeukolskyMode{T}
    horizon::NTuple{2,LocalSeries{T}}
    infinity::NTuple{2,I}
    paths::NTuple{4,Vector{Patch{T}}}
    seeds::NTuple{4,Tuple{Complex{T},NTuple{3,Complex{T}}}}
    match::T
    connection::NTuple{4,Complex{T}}
    tolerance::T
    order::Int
    high_frequency::Bool
    wkb_patches::Int
    infinity_method::Symbol
    cr_checks::Int
    cr_max_residual::T
    cr_tolerance::T
    cr_max_acceptance_ratio::T
    real_indices::NTuple{4,RealPatchIndex{T}}
end

"""
    solve_radial(s,l,m,a,omega; kwargs...)
    solve_radial(mode; tol=1e-13, match_x=-1, infinity=:auto, high_frequency=true)

Construct both homogeneous solutions and all scattering amplitudes. The four local
bases have leading P coefficient one; use `normalization=:unit` to obtain unit
transmission for the physical radial solutions. `infinity=:auto` uses the
residual-checked inverse-power expansion for real Float64 frequencies, including
low frequency. For complex frequencies and higher precision it selects the
confluent hypergeometric expansion below |omega|=0.01; `infinity=:hypergeometric`
requests that independent method explicitly.
"""
solve_radial(s,l,m,a,ω;lambda=nothing,kwargs...)=
    solve_radial(TeukolskyMode(s,l,m,a,ω;lambda);kwargs...)

function solve_radial(p::TeukolskyMode{T};tol=T(1e-13),match_x=-1,
                      order=40,infinity=:auto,high_frequency=true,
                      max_steps=20000,low_frequency_bits=192,cr_tol=nothing) where T
    tol=T(tol); xm=T(match_x)
    0<tol<1 || throw(ArgumentError("tol must lie in (0,1)"))
    tol>=10eps(T) || throw(ArgumentError("tol is below working precision; use BigFloat inputs"))
    isfinite(xm) && xm<0 || throw(DomainError(xm,"match_x must be finite and negative"))
    order>=12 || throw(ArgumentError("order must be at least 12"))
    infinity in (:auto,:asymptotic,:hypergeometric) || throw(ArgumentError("invalid infinity method"))
    method=infinity==:auto ?
        ((T!==Float64 || !iszero(imag(p.omega))) && abs(p.omega)<T(0.01) ?
         :hypergeometric : :asymptotic) : infinity
    localtol=max(tol/100,10eps(T))
    crtol=isnothing(cr_tol) ? 500eps(T)^(T(4)/5) : T(cr_tol)
    crtol>0 || throw(ArgumentError("cr_tol must be positive"))
    h=(horizon_series(p,:in;order,tol=localtol),horizon_series(p,:out;order,tol=localtol))
    ii=method==:hypergeometric ?
        low_frequency_pair(p;bits=low_frequency_bits) :
        (infinity_series(p,:in;tol=localtol),infinity_series(p,:out;tol=localtol))
    patches=Vector{Patch{T}}[]; seeds=Tuple{Complex{T},NTuple{3,Complex{T}}}[]
    states=NTuple{2,Complex{T}}[]; nwkb=0; cr_count=0; cr_max=zero(T); cr_ratio=zero(T)
    for j in 1:4
        localbasis=j<=2 ? h[j] : ii[j-2]
        # Start the low-frequency infinity bases in the wave zone and propagate
        # inward. Propagating the decaying outgoing near-zone solution outward
        # amplifies tiny admixtures of the growing independent solution.
        start=j<=2 ? -h[j].radius :
            method==:hypergeometric ? -max(T(8),T(p.l+1)/(p.kappa*abs(p.omega))) :
                                     -ii[j-2].radius
        # Complex-ray initialization keeps infinity waves oscillatory. Continue in
        # the same analytic sector to the real exterior. Real frequencies stay real.
        if j>2 && method==:asymptotic && !iszero(imag(p.omega))
            angle=atan(imag(p.omega),abs(real(p.omega)))
            start=Complex{T}(start)*exp(-im*sign(real(p.omega))*angle)
        end
        x0=Complex{T}(start)
        initial=Tuple(Complex{T}.(series_value(localbasis,x0)))
        all(isfinite,initial) || throw(ConvergenceError("boundary seed overflow; use higher precision"))
        cr=check_local_analyticity(p,z->series_value(localbasis,z),x0,initial,
                                  min(abs(x0),abs(1-x0))/2;tol=crtol,
                                  scalar=z->series_scalar(localbasis,z))
        # A truncated boundary polynomial may be ill-conditioned even when its
        # ODE residual is small. Move deeper into its valid asymptotic domain
        # until the *independent* analyticity/derivative check also passes.
        for _ in 1:24
            cr.passed && break
            x0*=j<=2 ? T(0.8) : T(1.2)
            initial=Tuple(Complex{T}.(series_value(localbasis,x0)))
            cr=check_local_analyticity(p,z->series_value(localbasis,z),x0,initial,
                                      min(abs(x0),abs(1-x0))/2;tol=crtol,
                                      scalar=z->series_scalar(localbasis,z))
        end
        cr.passed || throw(ConvergenceError("boundary basis $j failed Cauchy–Riemann check at $x0"))
        cr_count+=1; cr_max=max(cr_max,T(cr.residual))
        cr_ratio=max(cr_ratio,T(cr.acceptance_ratio))
        # The horizon high-frequency expansion is checked against Frobenius
        # before it may replace its seed.
        if j<=2 && high_frequency && abs(p.omega)>=5
            w=wkb_horizon(p,j==1 ? :in : :out)
            trial=horizon_wkb_value(p,w,x0)
            if relative_difference(initial,trial)<localtol
                cr=check_local_analyticity(p,z->horizon_wkb_value(p,w,z),x0,trial,
                                          abs(x0)/2;tol=crtol)
                if cr.passed
                    initial=Tuple(Complex{T}.(trial))
                    cr_count+=1; cr_max=max(cr_max,T(cr.residual))
                    cr_ratio=max(cr_ratio,T(cr.acceptance_ratio))
                end
            end
        end
        path,st,nw,cr=continue_path(p,x0,initial,xm;tol=localtol,order,high_frequency,max_steps,cr_tol=crtol)
        push!(patches,path); push!(seeds,(x0,initial)); push!(states,st); nwkb+=nw
        cr_count+=cr.checks; cr_max=max(cr_max,cr.max_residual)
        cr_ratio=max(cr_ratio,cr.max_acceptance_ratio)
    end
    hin,hout,iin,iout=states
    I(a,b)=a[1]*b[2]-a[2]*b[1]
    factor=iota(p,complex(xm))
    # x<0, d/dx log(-x)=1/x: both printed constants (48–49) need a minus sign.
    Wh=-(p.s+im*(p.epsilon+p.tau))
    Wi=-2im*p.epsilon*p.kappa
    co=(factor*I(hin,iout)/Wi,-factor*I(hin,iin)/Wi,
        factor*I(iout,hout)/Wh,-factor*I(iout,hin)/Wh)
    all(isfinite,co) || throw(ConvergenceError("nonfinite connection coefficients"))
    # Cache the physical solutions across the overlap. At low frequency the two
    # infinity bases almost cancel; evaluating their linear combination there
    # would destroy otherwise accurate boundary data.
    far=method==:hypergeometric ? -max(T(8),T(p.l+1)/(p.kappa*abs(p.omega))) :
                                 min(real(seeds[3][1]),real(seeds[4][1]),xm)
    near=max(real(seeds[1][1]),real(seeds[2][1]),xm)
    for (j,destination) in ((1,far),(4,near))
        ext,_,nw,cr=continue_path(p,xm,states[j],destination;tol=localtol,order,high_frequency,max_steps,cr_tol=crtol)
        append!(patches[j],ext); nwkb+=nw
        cr_count+=cr.checks; cr_max=max(cr_max,cr.max_residual)
        cr_ratio=max(cr_ratio,cr.max_acceptance_ratio)
    end
    RadialSolution{T,typeof(ii[1])}(p,h,ii,Tuple(patches),Tuple(seeds),xm,co,
                                   tol,order,high_frequency,nwkb,method,cr_count,cr_max,crtol,cr_ratio,
                                   Tuple(real_patch_index(path) for path in patches))
end

function basis_value(sol::RadialSolution{T},j::Int,x)::NTuple{3,Complex{T}} where T
    x=Complex{T}(x)
    loc=j<=2 ? sol.horizon[j] : sol.infinity[j-2]
    if j<=2 && abs(x)<=loc.radius
        return series_value(loc,x)
    elseif j>2 && sol.infinity_method==:asymptotic && abs(x)>=loc.radius
        return series_value(loc,x)
    end
    path=sol.paths[j]
    for patch in path
        abs(x-center(patch))<=patch.radius*(1+8eps(T)) &&
            return patch_value(sol.mode,patch,x)
    end
    # Outside cached discs (e.g. real queries beside a complex continuation ray):
    # continue from the nearest valid anchor without modifying the shared solution.
    seed,state=sol.seeds[j]
    distance=abs(seed-x)
    for patch in path
        if abs(center(patch)-x)<distance
            seed=center(patch); state=patch_value(sol.mode,patch,seed); distance=abs(seed-x)
        end
    end
    newpath,_st,_,_=continue_path(sol.mode,seed,state,x;tol=max(sol.tolerance/100,10eps(T)),
                                order=sol.order,high_frequency=sol.high_frequency,cr_tol=sol.cr_tolerance)
    isempty(newpath) ? state : patch_value(sol.mode,last(newpath),x)
end

"""Summary of all mandatory CR checks performed while constructing this solution."""
analyticity_report(sol::RadialSolution)=
    (checks=sol.cr_checks,max_residual=sol.cr_max_residual,tolerance=sol.cr_tolerance,
     max_acceptance_ratio=sol.cr_max_acceptance_ratio,
     method=:independent_real_imaginary_richardson_stencils)

function p_solution(sol::RadialSolution{T},branch,x;search_cache=true)::NTuple{3,Complex{T}} where T
    ci,co,hi,ho=sol.connection
    if branch==:in
        if search_cache
            for patch in sol.paths[1]
                abs(x-center(patch))<=patch.radius && return patch_value(sol.mode,patch,complex(x))
            end
        end
        x>=sol.match && return basis_value(sol,1,x)
        a=basis_value(sol,3,x); b=basis_value(sol,4,x)
        result=combine_states(a,b,ci,co)
        abs(ci*a[1])+abs(co*b[1])>50abs(result[1]) && return basis_value(sol,1,x)
        return result
    elseif branch==:up
        if search_cache
            for patch in sol.paths[4]
                abs(x-center(patch))<=patch.radius && return patch_value(sol.mode,patch,complex(x))
            end
        end
        x<=sol.match && return basis_value(sol,4,x)
        a=basis_value(sol,1,x); b=basis_value(sol,2,x)
        result=combine_states(a,b,hi,ho)
        abs(hi*a[1])+abs(ho*b[1])>50abs(result[1]) && return basis_value(sol,4,x)
        return result
    end
    throw(ArgumentError("radial branch must be :in or :up"))
end

"""Return `(R,dR/dr,d²R/dr²)` with derivatives evaluated from the local expansion."""
function radial(sol::RadialSolution{T},branch::Symbol,r::Real;normalization=:paper) where T
    r=T(r); rp=1+sol.mode.kappa
    isfinite(r) && r>rp || throw(DomainError(r,"radial evaluation requires finite r > rplus"))
    normalization in (:paper,:unit) || throw(ArgumentError("normalization must be :paper or :unit"))
    x=xcoordinate(sol.mode,r)
    state=physical_state(sol,branch,x)
    if normalization==:unit
        factors=normalization_factors(sol.mode)
        f=branch==:in ? factors[1] : factors[4]
        return state./f
    end
    state
end

function physical_state(sol::RadialSolution{T},branch,x)::NTuple{3,Complex{T}} where T
    branch in (:in,:up) || throw(ArgumentError("radial branch must be :in or :up"))
    j=branch==:in ? 1 : 4
    if T===Float64 && sol.infinity_method==:asymptotic && x<=sol.match
        ii,oo=sol.infinity
        if branch==:up && -x>=oo.radius
            return physical_infinity_value(sol.mode,oo,x,:out)
        elseif branch==:in && -x>=max(ii.radius,oo.radius)
            a=physical_infinity_value(sol.mode,ii,x,:in)
            b=physical_infinity_value(sol.mode,oo,x,:out)
            ci,co=sol.connection[1:2]
            result=combine_states(a,b,ci,co)
            abs(ci*a[1])+abs(co*b[1])<=50abs(result[1]) && return result
        end
    end
    index=sol.real_indices[j]
    if !isempty(index.boundaries)
        k=indexed_patch(index,x)
        if k>0
            patch=sol.paths[j][k]
            abs(x-center(patch))<=patch.radius &&
                return physical_patch_value(sol.mode,patch,x)
            # Only a rounded endpoint can reach this fallback.
            return to_radial(sol.mode,complex(x),p_solution(sol,branch,x))
        end
        return to_radial(sol.mode,complex(x),p_solution(sol,branch,x;search_cache=false))
    end
    for patch in sol.paths[j]
        abs(x-center(patch))<=patch.radius &&
            return physical_patch_value(sol.mode,patch,x)
    end
    to_radial(sol.mode,complex(x),p_solution(sol,branch,x))
end
(sol::RadialSolution)(branch::Symbol,r::Real;kwargs...)=radial(sol,branch,r;kwargs...)
function radial(sol::RadialSolution,branch::Symbol,rs::AbstractArray;kwargs...)
    map(r->radial(sol,branch,r;kwargs...),rs)
end

"""Derivatives through arbitrary nonnegative order; orders >=3 use Appendix C."""
function radial_derivatives(sol,branch,r,N::Integer=2;normalization=:paper)
    N>=0 || throw(ArgumentError("derivative order must be nonnegative"))
    st=radial(sol,branch,r;normalization)
    N<=2 && return collect(st[1:N+1])
    A,B,C=radial_polynomials(sol.mode)
    derivative_values(ode_series(pshift(A,r),pshift(B,r),pshift(C,r),st[1],st[2],N))
end

connection_coefficients(sol::RadialSolution)=
    (infinity_in=sol.connection[1],infinity_out=sol.connection[2],
     horizon_in=sol.connection[3],horizon_out=sol.connection[4])
function amplitudes(sol::RadialSolution;normalization=:paper)
    normalization in (:paper,:unit) || throw(ArgumentError("invalid normalization"))
    h1,h2,i1,i2=normalization_factors(sol.mode); c=sol.connection
    Bin=c[1]*i1; Bref=c[2]*i2; Btrans=h1
    Cref=c[3]*h1; Cinc=c[4]*h2; Ctrans=i2
    if normalization==:unit
        Bin/=Btrans; Bref/=Btrans; Cref/=Ctrans; Cinc/=Ctrans
        Btrans=one(Btrans); Ctrans=one(Ctrans)
    end
    (;Binc=Bin,Bref,Btrans,Cinc,Cref,Ctrans)
end
