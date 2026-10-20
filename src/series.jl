"""A numerical expansion or iteration did not meet its acceptance criterion."""
struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# Truncated power series, ascending coefficients. All operations preserve precision.
function pmul(a, b, N=length(a)+length(b)-2)
    c = zeros(promote_type(eltype(a), eltype(b)), N+1)
    for j in 0:min(N,length(b)-1), i in 0:min(N-j,length(a)-1)
        c[i+j+1] += a[i+1]*b[j+1]
    end
    c
end
function padd(a, b)
    c = zeros(promote_type(eltype(a),eltype(b)), max(length(a),length(b)))
    c[1:length(a)] .+= a
    c[1:length(b)] .+= b
    c
end
function pdiv(a,b,N)
    iszero(b[1]) && throw(DomainError(b[1],"singular series division"))
    c=zeros(promote_type(eltype(a),eltype(b)),N+1)
    for n in 0:N
        v=n<length(a) ? a[n+1] : zero(eltype(c))
        for j in 1:min(n,length(b)-1)
            v-=b[j+1]*c[n-j+1]
        end
        c[n+1]=v/b[1]
    end
    c
end
pder(a) = length(a)==1 ? [zero(a[1])] : [j*a[j+1] for j in 1:length(a)-1]
pint(a) = vcat(zero(a[1]), [a[j]/j for j in eachindex(a)])
function ppow(a, p, N)
    c=zeros(eltype(a),N+1); c[1]=a[1]^p
    for n in 1:N
        for k in 1:min(n,length(a)-1)
            c[n+1]+=((p+1)*k-n)*a[k+1]*c[n-k+1]
        end
        c[n+1]/=n*a[1]
    end
    c
end
function pexp(a,N)
    c=zeros(eltype(a),N+1); c[1]=exp(a[1])
    for n in 1:N
        for k in 1:min(n,length(a)-1)
            c[n+1]+=k*a[k+1]*c[n-k+1]
        end
        c[n+1]/=n
    end
    c
end
function pshift(a,x)
    c=zeros(promote_type(eltype(a),typeof(x)),length(a))
    for j in 0:length(a)-1, k in 0:j
        c[k+1]+=a[j+1]*binomial(j,k)*x^(j-k)
    end
    c
end

"""Evaluate a polynomial and its first two derivatives by differentiated Horner."""
function series_value(a::AbstractVector,z)
    series_value_prefix(a,z,length(a))
end
function series_value_prefix(a::AbstractVector,z,N)
    y=zero(a[1]*z); d=y; d2=y
    @inbounds for k in N:-1:1
        d2=d2*z+2d
        d=d*z+y
        y=y*z+a[k]
    end
    (y,d,d2)
end

@inline function series_scalar(a::AbstractVector,z)
    y=zero(a[1]*z)
    @inbounds for k in reverse(eachindex(a))
        y=y*z+a[k]
    end
    y
end

# Polynomial ODE A y'' + B y' + C y = 0, ordinary point.
# This uses the unnormalised y,y': it remains valid at zeros of y.
function ode_series(A,B,C,y,dy,N)
    N>=1 || throw(ArgumentError("order must be at least one"))
    a=zeros(promote_type(eltype(A),eltype(B),eltype(C),typeof(y),typeof(dy)),N+1)
    a[1]=y; a[2]=dy
    iszero(A[1]) && throw(DomainError(A[1],"ordinary expansion at a singular point"))
    for n in 0:N-2
        v=zero(eltype(a))
        for j in 1:min(n,length(A)-1)
            v+=A[j+1]*(n-j+2)*(n-j+1)*a[n-j+3]
        end
        for j in 0:min(n,length(B)-1)
            v+=B[j+1]*(n-j+1)*a[n-j+2]
        end
        for j in 0:min(n,length(C)-1)
            v+=C[j+1]*a[n-j+1]
        end
        a[n+3]=-v/(A[1]*(n+2)*(n+1))
    end
    a
end

function derivative_values(a)
    out=copy(a); f=one(real(a[1]))
    for n in 1:length(a)-1
        f*=n; out[n+1]*=f
    end
    out
end

relative_difference(a,b) = maximum(abs.(a.-b)) /
    max(maximum(abs.(a)),maximum(abs.(b)),floatmin(typeof(real(a[1]))))

# An explicit small tuple avoids boxed closure captures in branches that assign
# their local basis variables more than once.
@inline combine_states(a,b,c,d) =
    (c*a[1]+d*b[1],c*a[2]+d*b[2],c*a[3]+d*b[3])
