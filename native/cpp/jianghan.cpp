#include "../include/jianghan.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Z=std::complex<double>;
using V=std::vector<Z>;
using State=std::array<Z,3>;
const Z I(0,1);
constexpr double eps=std::numeric_limits<double>::epsilon();
constexpr double tiny=std::numeric_limits<double>::min();
const double crtol=500*std::pow(eps,.8);
thread_local std::string error;
bool finite(Z z) {return std::isfinite(z.real())&&std::isfinite(z.imag());}
void require(bool yes,const char *s){if(!yes) throw std::runtime_error(s);}
State plus(State a,State b,Z c,Z d){return {c*a[0]+d*b[0],c*a[1]+d*b[1],c*a[2]+d*b[2]};}
double magnitude(State a){return std::max({std::abs(a[0]),std::abs(a[1]),std::abs(a[2]),tiny});}
State horner(const V&a,Z z){State s{};
    if(z.imag()==0){double x=z.real();for(auto i=a.rbegin();i!=a.rend();++i){s[2]=s[2]*x+2.*s[1];s[1]=s[1]*x+s[0];s[0]=s[0]*x+*i;}}
    else for(auto i=a.rbegin();i!=a.rend();++i){s[2]=s[2]*z+2.*s[1];s[1]=s[1]*z+s[0];s[0]=s[0]*z+*i;}return s;}
State horner_prefix(const V&a,double x,int n){State s{};for(int j=n;j>=0;--j){s[2]=s[2]*x+2.*s[1];s[1]=s[1]*x+s[0];s[0]=s[0]*x+a[j];}return s;}
Z scalar(const V&a,Z z){Z y{};if(z.imag()==0){double x=z.real();for(auto i=a.rbegin();i!=a.rend();++i)y=y*x+*i;}else for(auto i=a.rbegin();i!=a.rend();++i)y=y*z+*i;return y;}
V add(V a,const V&b){a.resize(std::max(a.size(),b.size()));for(size_t j=0;j<b.size();++j)a[j]+=b[j];return a;}
V scale(V a,Z k){for(auto &v:a)v*=k;return a;}
V mul(const V&a,const V&b,int n){V c(n+1);for(int j=0;j<=n&&j<int(b.size());++j)for(int i=0;i<=n-j&&i<int(a.size());++i)c[i+j]+=a[i]*b[j];return c;}
V divpoly(const V&a,const V&b,int n){V c(n+1);require(std::abs(b[0])>0,"singular power series division");for(int i=0;i<=n;++i){Z v=i<int(a.size())?a[i]:Z{};for(int j=1;j<=i&&j<int(b.size());++j)v-=b[j]*c[i-j];c[i]=v/b[0];}return c;}
V deriv(const V&a){if(a.size()<2)return V{0};V b(a.size()-1);for(size_t j=1;j<a.size();++j)b[j-1]=double(j)*a[j];return b;}
V integ(const V&a){V b(a.size()+1);for(size_t j=0;j<a.size();++j)b[j+1]=a[j]/double(j+1);return b;}
V powpoly(const V&a,double p,int n){V c(n+1);c[0]=std::pow(a[0],p);for(int i=1;i<=n;++i){for(int k=1;k<=i&&k<int(a.size());++k)c[i]+=((p+1)*k-i)*a[k]*c[i-k];c[i]/=double(i)*a[0];}return c;}
V shift(const V&a,Z x){V c(a.size());for(int j=int(a.size())-1;j>=0;--j){for(int k=int(a.size())-1;k>0;--k)c[k]=c[k]*x+c[k-1];c[0]=c[0]*x+a[j];}return c;}

// Guard elementary phases with self-contained double-double arithmetic.
// Apple's arm64 long double has only 53 significand bits.
struct DD{double h,l;DD(double a=0,double b=0):h(a),l(b){}};
DD renorm(double a,double b){double h=a+b;return {h,b-(h-a)};}
DD operator+(DD a,DD b){double h=a.h+b.h,z=h-a.h;double l=(a.h-(h-z))+(b.h-z)+a.l+b.l;return renorm(h,l);}
DD operator-(DD a){return {-a.h,-a.l};}
DD operator-(DD a,DD b){return a+-b;}
DD operator*(DD a,DD b){double h=a.h*b.h,l=std::fma(a.h,b.h,-h)+a.h*b.l+a.l*b.h+a.l*b.l;return renorm(h,l);}
DD operator/(DD a,DD b){double q=a.h/b.h;DD r=a-b*DD(q);double q2=(r.h+r.l)/b.h;DD out=DD(q)+DD(q2);r=a-b*out;return out+DD((r.h+r.l)/b.h);}
DD sqrtdd(DD a){double h=std::sqrt(a.h);return DD(h)+(a-DD(h)*DD(h))/DD(2*h);}
DD logdd(DD a){
    require(a.h>0&&std::isfinite(a.h),"guard phase logarithm outside finite range");
    int e;std::frexp(a.h,&e);DD m(std::ldexp(a.h,-e),std::ldexp(a.l,-e));
    if(m.h<.7071067811865475244){m=m*DD(2);--e;}
    DD t=(m-DD(1))/(m+DD(1)),t2=t*t,sum=t,p=t;
    for(int k=3;k<=43;k+=2){p=p*t2;sum=sum+p/DD(k);if(std::abs(p.h)<1e-35*std::abs(sum.h))break;}
    return sum*DD(2)+DD(e)*DD(.69314718055994530942,2.3190468138462995584e-17);
}
DD atan_positive(DD x){
    bool reciprocal=x.h>1;if(reciprocal)x=DD(1)/x;
    for(int k=0;k<3;++k)x=x/(DD(1)+sqrtdd(DD(1)+x*x));
    DD x2=x*x,p=x,sum=x;
    for(int k=3;k<=43;k+=2){p=-p*x2;sum=sum+p/DD(k);}
    sum=sum*DD(8);
    return reciprocal?DD(1.57079632679489661923,6.1232339957367660359e-17)-sum:sum;
}
struct CZ{DD r,i;CZ(DD a={},DD b={}):r(a),i(b){} CZ(Z z):r(z.real()),i(z.imag()){}};
CZ operator+(CZ a,CZ b){return {a.r+b.r,a.i+b.i};}
CZ operator-(CZ a){return {-a.r,-a.i};}
CZ operator-(CZ a,CZ b){return a+-b;}
CZ operator*(CZ a,CZ b){return {a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r};}
CZ logwide(CZ z){
    if(z.i.h==0&&z.i.l==0&&z.r.h>0)return {logdd(z.r),DD(0)};
    DD re=logdd(z.r*z.r+z.i*z.i)/DD(2);
    DD ar=std::abs(z.r.h)==0?DD(1.57079632679489661923,6.1232339957367660359e-17):
        atan_positive((z.i.h<0?-z.i:z.i)/(z.r.h<0?-z.r:z.r));
    if(z.r.h<0)ar=DD(3.14159265358979323846,1.2246467991473532072e-16)-ar;
    if(z.i.h<0)ar=-ar;
    return {re,ar};
}
Z phase(Z sigma,Z rho,Z eta,Z x){
    bool real=x.imag()==0&&x.real()<0;
    Z a=sigma*x,b=real?rho*std::log(-x.real()):rho*std::log(-x),
      c=real?eta*std::log(1-x.real()):eta*std::log(Z(1)-x);
    if(std::max({std::abs(a),std::abs(b),std::abs(c)})<=128)return std::exp(a+b+c);
    CZ z(x),wide=CZ(sigma)*z+CZ(rho)*logwide(-z)+CZ(eta)*logwide(CZ(DD(1))-z);
    return std::exp(Z(wide.r.h,wide.i.h))*std::exp(Z(wide.r.l,wide.i.l));
}
struct Mode{
    int s,l,m;double a,k,rp;Z w,lambda,e,t;V b,c,normal;
    std::array<Z,4>roots;bool roots_valid=false;
    Mode(int s_,int l_,int m_,double a_,Z w_,Z lambda_):s(s_),l(l_),m(m_),a(a_),w(w_),lambda(lambda_){
        require(l>=std::max(std::abs(s),std::abs(m)),"invalid spherical indices");
        require(std::isfinite(a)&&std::abs(a)<1,"requires finite |a| < 1");
        require(finite(w)&&std::abs(w)>0&&finite(lambda),"nonfinite mode or zero frequency");
        k=std::sqrt((1-a)*(1+a));rp=1+k;e=2.*w;t=(e-double(m)*a)/k;
        require(std::abs(e+t)>32*eps*std::max({1.,std::abs(e),std::abs(t)}),"synchronous frequency needs logarithmic basis");
        b={1.-s-I*(e+t),-2.*(1.-I*e*k-I*t),-2.*I*e*k};
        c={lambda-e*e+I*e*k*double(1-2*s)+double(s*(s+1))+t*(I+t),2.*e*k*(-I+I*double(s)+e-t)};
        V D{a*a,-2.,1.},K{a*a*w-double(m)*a,0.,w};
        V C=add(add(scale(mul({lambda,-4.*I*double(s)*w},D,4),-1.),mul(K,K,4)),
                scale(mul({-1.,1.},K,4),-2.*I*double(s)));
        normal=shift(C,rp);double fac=-1/(4*k*k);
        for(auto &n:normal){n*=fac;fac*=-2*k;}
        normal=add(normal,add(scale({1.,-2.,2.},-(s+1)/2.),scale({1.,-4.,4.},(s+1.)*(s+1.)/4.)));
        // Scale the quartic before simultaneous Durand-Kerner iteration. Turning
        // roots are computed once; a failed solve disables WKB candidates.
        if(std::abs(w)<5)return;
        double scale=1.;for(int j=0;j<4;++j)scale=std::max(scale,std::pow(std::abs(normal[j]/normal[4]),1./(4-j)));
        V poly(5);for(int j=0;j<=4;++j)poly[j]=normal[j]/normal[4]*std::pow(scale,j-4);
        for(int j=0;j<4;++j)roots[j]=std::polar(1.,2*3.14159265358979323846*(j+.137)/4);
        for(int iter=0;iter<200;++iter){double change=0;auto previous=roots;
            for(int j=0;j<4;++j){Z den=1.;for(int k=0;k<4;++k)if(j!=k)den*=previous[j]-previous[k];
                Z delta=scalar(poly,previous[j])/den;roots[j]-=delta;change=std::max(change,std::abs(delta));}
            if(change<64*eps){roots_valid=true;break;}}
        if(!roots_valid){roots_valid=true;for(Z z:roots){double bound=0,power=1;for(Z a:poly){bound+=std::abs(a)*power;power*=std::abs(z);}
            if(!finite(z)||std::abs(scalar(poly,z))>128*eps*bound)roots_valid=false;}}
        for(auto&r:roots)r*=scale;
    }
    std::array<Z,4> factors()const{
        Z q=w-double(m)*a/(2*rp);
        return {std::exp(double(s)*std::log(4*k*k)+2.*I*q*std::log(k)+I*q*rp),
          std::exp(-2.*I*q*std::log(k)-I*q*rp),
          std::exp(std::log(2*k)+2.*I*w*std::log(k)+I*w*rp),
          std::exp(double(2*s+1)*std::log(2*k)-2.*I*w*std::log(k)-I*w*rp)};
    }
};
std::array<Z,3> transform(const Mode&p,Z x){
    Z a=-double(p.s)-I*(p.e+p.t)/2.,b=I*(p.e-p.t)/2.;
    return {phase(I*p.e*p.k,a,b,x),I*p.e*p.k+a/x-b/(1.-x),-a/(x*x)-b/((1.-x)*(1.-x))};
}
State toradial(const Mode&p,Z x,State a){auto [f,l,lp]=transform(p,x);return {f*a[0],-f*(a[1]+l*a[0])/(2*p.k),f*(a[2]+2.*l*a[1]+(l*l+lp)*a[0])/(4*p.k*p.k)};}
State normal_to_p(const Mode&p,Z x,State a){
    double q=-(p.s+1)/2.;Z E=std::exp(q*(std::log(-x)+std::log(1.-x))),L=q*(1./x-1./(1.-x)),Lp=q*(-1./(x*x)-1./((1.-x)*(1.-x)));
    auto [F,lt,ltp]=transform(p,x);Z g=E/F;L-=lt;
    return {g*a[0],g*(a[1]+L*a[0]),g*(a[2]+2.*L*a[1]+(L*L+Lp-ltp)*a[0])};
}
State normal_to_radial(const Mode&p,Z x,State a){
    if(x.imag()==0&&x.real()<0){double z=x.real(),q=-(p.s+1)/2.,
        E=std::exp(q*(std::log(-z)+std::log(1-z))),L=q*(1/z-1/(1-z)),Lp=q*(-1/(z*z)-1/((1-z)*(1-z)));
        return {E*a[0],-E*(a[1]+L*a[0])/(2*p.k),E*(a[2]+2*L*a[1]+(L*L+Lp)*a[0])/(4*p.k*p.k)};}
    double q=-(p.s+1)/2.;Z E=std::exp(q*(std::log(-x)+std::log(1.-x))),L=q*(1./x-1./(1.-x)),Lp=q*(-1./(x*x)-1./((1.-x)*(1.-x)));
    return {E*a[0],-E*(a[1]+L*a[0])/(2*p.k),E*(a[2]+2.*L*a[1]+(L*L+Lp)*a[0])/(4*p.k*p.k)};
}
V ordinary(const Mode&p,Z x,Z y,Z dy,int n){
    V a(n+1);a[0]=y;a[1]=dy;Z A0=x*(1.-x),A1=1.-2.*x;
    Z B0=scalar(p.b,x),B1=p.b[1]+2.*p.b[2]*x,C0=scalar(p.c,x);
    for(int i=0;i<=n-2;++i){
        Z v=(A1*double(i*(i+1))+B0*double(i+1))*a[i+1]+(-double(i*(i-1))+B1*double(i)+C0)*a[i];
        if(i>0)v+=(p.b[2]*double(i-1)+p.c[1])*a[i-1];
        a[i+2]=-v/(A0*double((i+2)*(i+1)));
    }return a;
}
struct Local{
    bool horizon;V coeff;Z rho,sigma;double radius;
    std::array<int,32>prefix{};
    void build_prefix(){
        double r=radius;
        for(int bin=0;bin<32;++bin,r*=2){V weights(coeff.size());double power=1;for(size_t n=0;n<coeff.size();++n){weights[n]=std::abs(coeff[n])*power*std::max(1.,double(n*(n+1)));power/=r;}
            double tail=0;int n=int(coeff.size())-1;for(;n>0;--n){double trial=tail+weights[n].real();if(trial>eps/4)break;tail=trial;}prefix[bin]=n;}
    }
    State value(Z x)const{State a=horner(coeff,horizon?x:1./x);
        if(!horizon){a[2]=a[2]/std::pow(x,4)+2.*a[1]/std::pow(x,3);a[1]=-a[1]/(x*x);}
        Z f=phase(sigma,rho,0.,x),l=sigma+rho/x;
        return {f*a[0],f*(a[1]+l*a[0]),f*(a[2]+2.*l*a[1]+(l*l-rho/(x*x))*a[0])};}
    Z value_only(Z x)const{return phase(sigma,rho,0.,x)*scalar(coeff,horizon?x:1./x);}
    State physical_infinity_prefactor(const Mode&p,double x,Z F)const{
        require(!horizon&&x<0,"physical infinity requires real exterior");
        int exponent=0;std::frexp(-x/radius,&exponent);int bin=std::max(0,std::min(31,exponent-1));
        State a=horner_prefix(coeff,1/x,prefix[bin]);double x2=x*x;
        a[2]=a[2]/(x2*x2)+2.*a[1]/(x2*x);a[1]=-a[1]/x2;
        bool outgoing=std::abs(sigma)>0;
        Z sig=(outgoing?-I:I)*p.e*p.k,alpha=outgoing?Z(-2*p.s-1)+I*p.e:Z(-1)-I*p.e,
          eta=I*(p.e-p.t)/2.;
        Z L=sig+alpha/x+eta/(x*(x-1)),Lp=-alpha/x2-eta*(2*x-1)/(x2*(x-1)*(x-1));
        return {F*a[0],-F*(a[1]+L*a[0])/(2*p.k),F*(a[2]+2.*L*a[1]+(L*L+Lp)*a[0])/(4*p.k*p.k)};
    }
    State physical_infinity(const Mode&p,double x)const{
        bool outgoing=std::abs(sigma)>0;
        Z sig=(outgoing?-I:I)*p.e*p.k,alpha=outgoing?Z(-2*p.s-1)+I*p.e:Z(-1)-I*p.e,
          eta=I*(p.e-p.t)/2.,linear=sig*x,power=alpha*std::log(-x),rest=eta*std::log1p(-1/x),F;
        if(std::max({std::abs(linear),std::abs(power),std::abs(rest)})<=128)F=std::exp(linear+power+rest);
        else{
            CZ wide=CZ(sig)*CZ(DD(x))+CZ(alpha)*CZ(logdd(DD(-x)))+
                    CZ(eta)*CZ(logdd(DD(1)-DD(1)/DD(x)));
            F=std::exp(Z(wide.r.h,wide.i.h))*std::exp(Z(wide.r.l,wide.i.l));
        }
        return physical_infinity_prefactor(p,x,F);
    }
};
std::array<Z,2> infinity_phases(const Mode&p,double x){
    double lx=std::log(-x),lp=std::log1p(-1/x);
    Z linear=I*p.e*p.k*x,power=I*p.e*lx,common=I*(p.e-p.t)/2.*lp,base=linear-power;
    if(std::max({std::abs(linear),std::abs(power),std::abs(common),double(std::abs(2*p.s+1))*std::abs(lx)})<=128)
        return {std::exp(base+common-lx),std::exp(-base+common-double(2*p.s+1)*lx)};
    DD L=logdd(DD(-x)),P=logdd(DD(1)-DD(1)/DD(x));
    CZ B=CZ(I*p.e*p.k)*CZ(DD(x))-CZ(I*p.e)*CZ(L),C=CZ(I*(p.e-p.t)/2.)*CZ(P);
    CZ a=B+C-CZ(L),b=-B+C-CZ(DD(2*p.s+1)*L);
    return {std::exp(Z(a.r.h,a.i.h))*std::exp(Z(a.r.l,a.i.l)),std::exp(Z(b.r.h,b.i.h))*std::exp(Z(b.r.l,b.i.l))};
}
Local horizon(const Mode&p,bool out,int order,double tol){
    Local q{true,V(order+1),out?1.-p.b[0]:Z{},0.,.6};q.coeff[0]=1;
    for(int n=1;n<=order;++n){Z u=double(n-1)+q.rho,v=(-u*(u-1.)+p.b[1]*u+p.c[0])*q.coeff[n-1];
        if(n>=2)v+=(p.b[2]*(u-1.)+p.c[1])*q.coeff[n-2];
        Z d=(double(n)+q.rho)*(double(n-1)+q.rho+p.b[0]);require(std::abs(d)>0,"resonant horizon recurrence");q.coeff[n]=-v/d;}
    for(int n=order-3;n<=order;++n)if(std::abs(q.coeff[n])>0)q.radius=std::min(q.radius,std::pow(tol/std::abs(q.coeff[n]),1./n));
    q.radius*=.8;return q;
}
Local infinity(const Mode&p,bool out,double tol){
    constexpr int order=180;
    Local q{false,V(order+1),out?I*p.e-double(p.s)+I*p.t-1.:-I*p.e+double(p.s)+I*p.t-1.,out?-2.*I*p.e*p.k:Z{},0};
    Z B2=p.b[2]-2.*q.sigma,B1=p.b[1]+2.*q.sigma-2.*q.rho,B0=p.b[0]+2.*q.rho,
      C0=2.*q.sigma*q.rho-q.rho*(q.rho-1.)+p.b[0]*q.sigma+p.b[1]*q.rho+p.c[0],Cm=q.rho*(q.rho-1.+p.b[0]);
    q.coeff[0]=1;double best=INFINITY;int N=12;
    for(int n=1;n<=order;++n){Z v=(-double((n-1)*n)-double(n-1)*B1+C0)*q.coeff[n-1];
        if(n>=2)v+=(double((n-2)*(n-1))-double(n-2)*B0+Cm)*q.coeff[n-2];
        q.coeff[n]=v/(double(n)*B2);
        double an=std::abs(q.coeff[n]);if(!std::isfinite(an))break;
        if(n>=12&&an>0){double r=std::exp((std::log(an)-std::log(tol))/n);if(r<best){best=r;N=n;}}}
    require(std::isfinite(best),"no finite infinity expansion");q.coeff.resize(N+1);q.radius=std::max(2.,1.15*best);
    for(int tries=0;tries<100;++tries){Z x=-q.radius;auto [v,d,d2]=horner(q.coeff,1./x);d2=d2/std::pow(x,4)+2.*d/std::pow(x,3);d=-d/(x*x);
        Z a=x*(1.-x)*d2,b=(B0+B1*x+B2*x*x)*d,c=(C0+Cm/x)*v;
        if(std::abs(a+b+c)<std::max(tol,50*eps)*std::max({std::abs(a),std::abs(b),std::abs(c),tiny})){q.build_prefix();return q;}q.radius*=1.1;}
    throw std::runtime_error("infinity residual check failed");
}
struct CR{bool pass;double residual,ratio;};
template<class F> CR check_cr(F f,Z z,Z derivative,double radius){
    double bound=std::min({radius,std::abs(z),std::abs(1.-z)})/4.;
    require(bound>0&&std::isfinite(bound),"invalid CR radius");Z f0=f(z);
    double scale=bound;if(std::abs(derivative)>0&&std::abs(f0)>0)scale=std::min(scale,std::abs(f0/derivative));
    double h=std::min(bound/8,std::pow(eps,1./7)*scale);
    auto spacing=[](double v){v=std::abs(v);return std::nextafter(v,INFINITY)-v;};
    double grid=4*std::max(spacing(z.real()),spacing(z.imag()));h=grid*std::nearbyint(h/grid);
    if(!(h>8*eps*std::max(std::abs(z),tiny)))return {false,INFINITY,INFINITY};
    double size=std::abs(f0);
    auto stencil=[&](Z direction){Z fp=f(z+direction*h),fm=f(z-direction*h),fpp=f(z+direction*(2*h)),fmm=f(z-direction*(2*h)),fph=f(z+direction*(h/2)),fmh=f(z-direction*(h/2));
      size=std::max({size,std::abs(fp),std::abs(fm),std::abs(fpp),std::abs(fmm),std::abs(fph),std::abs(fmh)});
      Z coarse=(8.*(fp-fm)-(fpp-fmm))/(12*h),fine=(8.*(fph-fmh)-(fp-fm))/(6*h);return (16.*fine-coarse)/15.;};
    Z dx=stencil(1.),dy=stencil(I),cr=dx+I*dy;
    double mag=std::max({std::abs(dx),std::abs(dy),std::abs(derivative),tiny}),mis=std::max(std::abs(dx-derivative),std::abs(dy-I*derivative));
    double ratio=std::max(std::abs(cr),mis)/(crtol*mag+64*eps*size/h);
    return {finite(dx)&&finite(dy)&&std::isfinite(ratio)&&ratio<=1,std::abs(cr)/mag,ratio};
}
CR check_poly_cr(const V&coeff,Z center,Z z,Z derivative,double radius){
    // Evaluate the twelve *independent* directional probes together. The Horner
    // order at each point is unchanged; only independent points are vectorized.
    double bound=std::min({radius,std::abs(z),std::abs(1.-z)})/4.;
    require(bound>0&&std::isfinite(bound),"invalid CR radius");Z f0=scalar(coeff,z-center);
    double scale=bound;if(std::abs(derivative)>0&&std::abs(f0)>0)scale=std::min(scale,std::abs(f0/derivative));
    double h=std::min(bound/8,std::pow(eps,1./7)*scale);
    auto spacing=[](double v){v=std::abs(v);return std::nextafter(v,INFINITY)-v;};
    double grid=4*std::max(spacing(z.real()),spacing(z.imag()));h=grid*std::nearbyint(h/grid);
    if(!(h>8*eps*std::max(std::abs(z),tiny)))return {false,INFINITY,INFINITY};
    alignas(32) double xr[12],xi[12],re[12]{},im[12]{};
    double steps[6]{h,-h,2*h,-2*h,h/2,-h/2};
    for(int axis=0;axis<2;++axis)for(int j=0;j<6;++j){Z q=z+(axis?I:Z(1))*steps[j]-center;xr[6*axis+j]=q.real();xi[6*axis+j]=q.imag();}
    for(auto c=coeff.rbegin();c!=coeff.rend();++c){double cr=c->real(),ci=c->imag();
        for(int j=0;j<12;++j){double real=re[j]*xr[j]-im[j]*xi[j]+cr,imag=re[j]*xi[j]+im[j]*xr[j]+ci;re[j]=real;im[j]=imag;}}
    Z values[12];double size=std::abs(f0);
    for(int j=0;j<12;++j){values[j]=Z(re[j],im[j]);size=std::max(size,std::abs(values[j]));}
    auto stencil=[&](int j){Z coarse=(8.*(values[j]-values[j+1])-(values[j+2]-values[j+3]))/(12*h),fine=(8.*(values[j+4]-values[j+5])-(values[j]-values[j+1]))/(6*h);return (16.*fine-coarse)/15.;};
    Z dx=stencil(0),dy=stencil(6),cr=dx+I*dy;
    double mag=std::max({std::abs(dx),std::abs(dy),std::abs(derivative),tiny}),mis=std::max(std::abs(dx-derivative),std::abs(dy-I*derivative));
    double ratio=std::max(std::abs(cr),mis)/(crtol*mag+64*eps*size/h);
    return {finite(dx)&&finite(dy)&&std::isfinite(ratio)&&ratio<=1,std::abs(cr)/mag,ratio};
}
struct WKB{Z beta;V eta,pref;std::array<V,2> combined,lower;};
WKB make_wkb(const Mode&p,Z x){
    constexpr int degree=40,order=12;
    V f=divpoly(shift(p.normal,x),shift({0.,0.,1.,-2.,1.},x),degree);Z beta=std::sqrt(f[0]);f=scale(f,1./f[0]);
    V sq=powpoly(f,.5,degree),isq=powpoly(f,-.5,degree);
    V num=add(scale(mul(f,deriv(deriv(f)),degree-2),4.),scale(mul(deriv(f),deriv(f),degree-2),-5.));
    V phi=divpoly(num,scale(mul(mul(f,f,degree),f,degree),16.),degree-2),kernel=mul(phi,sq,degree-2);
    WKB w{beta,integ(sq),powpoly(f,-.25,degree),{},{}};
    V a{1.};std::array<Z,2>fac{1.,1.};
    for(int n=0;n<=order;++n){
        for(int j=0;j<2;++j){w.combined[j]=add(w.combined[j],scale(a,fac[j]));if(n<=order-2)w.lower[j]=add(w.lower[j],scale(a,fac[j]));fac[j]*=(j==0?1.:-1.)/beta;}
        if(n<order){int N=degree-n-1;a=add(scale(mul(deriv(a),isq,N),-.5),scale(integ(mul(kernel,a,N-1)),.5));if(int(a.size())>N+1)a.resize(N+1);}
    }return w;
}
State wkb_value(const WKB&w,Z z,int sign,bool lower=false){
    auto [eta,deta,d2eta]=horner(w.eta,z);auto [h,dh,d2h]=horner(w.pref,z);auto [s,ds,d2s]=horner(lower?w.lower[sign==1?0:1]:w.combined[sign==1?0:1],z);
    Z L=double(sign)*w.beta*deta,E=std::exp(double(sign)*w.beta*eta),y=h*s,d=dh*s+h*ds,d2=d2h*s+2.*dh*ds+h*d2s;
    return {E*y,E*(d+L*y),E*(d2+2.*L*d+(L*L+double(sign)*w.beta*d2eta)*y)};
}
struct Patch{
    Z center;double radius;V coeff;std::unique_ptr<WKB>w;std::array<Z,2>weights;
    State value(const Mode&p,Z x,bool lower=false)const{
        if(!w)return horner(coeff,x-center);
        return normal_to_p(p,x,plus(wkb_value(*w,x-center,1,lower),wkb_value(*w,x-center,-1,lower),weights[0],weights[1]));
    }
    State physical(const Mode&p,Z x)const{
        if(!w)return toradial(p,x,horner(coeff,x-center));
        return normal_to_radial(p,x,plus(wkb_value(*w,x-center,1),wkb_value(*w,x-center,-1),weights[0],weights[1]));
    }
};
std::array<Z,2> solve2(State a,State b,State y){Z det=a[0]*b[1]-a[1]*b[0];require(finite(det)&&std::abs(det)>0,"singular matching");return {(y[0]*b[1]-y[1]*b[0])/det,(a[0]*y[1]-a[1]*y[0])/det};}
double residual(const Mode&p,Z x,State y){Z a=x*(1.-x)*y[2],b=scalar(p.b,x)*y[1],c=scalar(p.c,x)*y[0];return std::abs(a+b+c)/std::max({std::abs(a),std::abs(b),std::abs(c),tiny});}
struct Index{
    std::vector<double>bounds;std::vector<int>at,between;
    void build(const std::vector<Patch>&path){
        struct Event{double x;int n;bool start;};std::vector<Event>events;
        for(size_t i=0;i<path.size();++i){const auto&p=path[i];if(p.center.imag()!=0)return;events.push_back({std::nextafter(p.center.real()-p.radius,-INFINITY),int(i),true});events.push_back({std::nextafter(p.center.real()+p.radius,INFINITY),int(i),false});}
        std::sort(events.begin(),events.end(),[](auto&a,auto&b){return a.x<b.x;});std::vector<bool>active(path.size());
        auto first=[&](){for(size_t k=0;k<active.size();++k)if(active[k])return int(k);return -1;};
        for(size_t j=0;j<events.size();){size_t k=j+1;while(k<events.size()&&events[k].x==events[j].x)++k;
            for(size_t n=j;n<k;++n)if(events[n].start)active[events[n].n]=true;
            bounds.push_back(events[j].x);at.push_back(first());
            for(size_t n=j;n<k;++n)if(!events[n].start)active[events[n].n]=false;
            between.push_back(first());j=k;}
    }
    int lookup(double x)const{auto it=std::upper_bound(bounds.begin(),bounds.end(),x);if(it==bounds.begin())return -1;size_t k=it-bounds.begin()-1;return x==bounds[k]?at[k]:between[k];}
};
struct Solver{
    Mode mode;double tol,localtol;int order,checks=0,taylor=0,wkb=0;double crmax=0,crratio=0;
    std::array<Local,4>local;std::array<std::vector<Patch>,4>paths;std::array<Index,4>indices;
    std::array<Z,4>seedx,connection,norm;std::array<State,4>seeds,matched;
    Solver(int s,int l,int m,double a,Z w,Z lambda,double tol_,int order_):mode(s,l,m,a,w,lambda),tol(tol_),localtol(std::max(tol_/100,10*eps)),order(order_){
        require(tol>=10*eps&&tol<1&&std::isfinite(tol),"invalid Float64 tolerance");require(order>=12&&order<=200,"order must be 12...200");
        norm=mode.factors();local={horizon(mode,false,order,localtol),horizon(mode,true,order,localtol),infinity(mode,false,localtol),infinity(mode,true,localtol)};
        for(int j=0;j<4;++j){
            Z x=-local[j].radius;
            if(j>1&&mode.w.imag()!=0){double angle=std::atan2(mode.w.imag(),std::abs(mode.w.real()));x*=std::exp(-I*(mode.w.real()<0?-1.:1.)*angle);}
            State st{};CR cr{false,0,0};
            for(int i=0;i<=24;++i){st=local[j].value(x);require(finite(st[0])&&finite(st[1])&&finite(st[2]),"boundary seed overflow");cr=check_cr([&](Z z){return local[j].value_only(z);},x,st[1],std::min(std::abs(x),std::abs(1.-x))/2);
                if(cr.pass)break;x*=j<2?.8:1.2;}
            require(cr.pass,"boundary failed Cauchy-Riemann test");record(cr);
            seedx[j]=x;seeds[j]=st;matched[j]=continue_to(x,st,-1.,paths[j]);
        }
        Z x=-1.,factor=std::exp(2.*I*mode.k*mode.e*x+(double(mode.s+1)-I*mode.t+I*mode.e)*std::log(1.-x)+(double(1-mode.s)-I*mode.t-I*mode.e)*std::log(-x));
        auto wr=[](State a,State b){return a[0]*b[1]-a[1]*b[0];};
        Z Wh=-(double(mode.s)+I*(mode.e+mode.t)),Wi=-2.*I*mode.e*mode.k;
        connection={factor*wr(matched[0],matched[3])/Wi,-factor*wr(matched[0],matched[2])/Wi,factor*wr(matched[3],matched[1])/Wh,-factor*wr(matched[3],matched[0])/Wh};
        for(Z c:connection)require(finite(c),"nonfinite connection coefficients");
        continue_to(-1.,matched[0],std::min({seedx[2].real(),seedx[3].real(),-1.}),paths[0]);
        continue_to(-1.,matched[3],std::max({seedx[0].real(),seedx[1].real(),-1.}),paths[3]);
        for(int j=0;j<4;++j)indices[j].build(paths[j]);
    }
    void record(CR cr){++checks;crmax=std::max(crmax,cr.residual);crratio=std::max(crratio,cr.ratio);}
    State continue_to(Z x,State st,Z target,std::vector<Patch>&path){
        for(int n=0;n<100000;++n){
            if(std::abs(target-x)<=8*eps*std::max(1.,std::abs(target)))return st;
            Z dir=(target-x)/std::abs(target-x),h=dir*std::min(std::abs(target-x),.4*std::min(std::abs(x),std::abs(1.-x)));
            auto probe=[&](){Z mid=x+h/2.;double offset=std::min(std::abs(h)/16,1./(1+std::abs(mode.e*mode.k)+std::abs(mode.t)/std::abs(mid)));return mid+I*dir*offset;};
            bool accepted=false;Patch p{x,std::abs(h),{},nullptr,{}};State trial{};
            Z f=scalar(mode.normal,x)/(x*x*(1.-x)*(1.-x));
            if(mode.roots_valid&&std::abs(mode.w)>=5&&std::abs(std::sqrt(f)*h)>8){
                double rad=.45*std::min(std::abs(x),std::abs(1.-x));
                for(Z root:mode.roots)rad=std::min(rad,.45*std::abs(x-root));
                h=dir*std::min(std::abs(h),rad);p.radius=std::abs(h);
                p.w=std::make_unique<WKB>(make_wkb(mode,x));
                p.weights=solve2(normal_to_p(mode,x,wkb_value(*p.w,0.,1)),normal_to_p(mode,x,wkb_value(*p.w,0.,-1)),st);
                trial=p.value(mode,x+h);State low=p.value(mode,x+h,true),diff=plus(trial,low,1.,-1.);
                if(magnitude(diff)<localtol*std::max(magnitude(trial),magnitude(low))&&residual(mode,x+h,trial)<10*localtol&&residual(mode,x+h/2.,p.value(mode,x+h/2.))<10*localtol){
                    Z z=probe();auto v=p.value(mode,z);CR cr=check_cr([&](Z q){return p.value(mode,q)[0];},z,v[1],std::abs(h)/4);
                    if(cr.pass){accepted=true;record(cr);++wkb;}}
            }
            if(!accepted){
                p.w.reset();p.coeff=ordinary(mode,x,st[0],st[1],order);
                for(int retry=0;retry<100;++retry){
                    trial=horner(p.coeff,h);
                    double size=std::max({std::abs(trial[0]),std::abs(h*trial[1]),std::abs(st[0]),eps*std::abs(st[1]),tiny}),tail=0;
                    double power=std::pow(std::abs(h),order-3);
                    for(int k=order-3;k<=order;++k){tail+=std::abs(p.coeff[k])*power*k;power*=std::abs(h);}
                    if(std::isfinite(tail)&&tail<=localtol*size&&finite(trial[0])&&finite(trial[1])&&finite(trial[2])){
                        Z z=probe();CR cr=check_poly_cr(p.coeff,x,z,horner(p.coeff,z-x)[1],std::abs(h)/4);
                        if(cr.pass){accepted=true;record(cr);++taylor;break;}
                    }
                    h/=2.;require(std::abs(h)>eps*std::max(std::abs(x),1.),"Taylor continuation step underflow");
                }
            }
            require(accepted,"Taylor continuation failed tolerance");p.radius=std::abs(h);path.push_back(std::move(p));x+=h;st=trial;
        }throw std::runtime_error("continuation exceeded 100000 patches");
    }
    int find_patch(int j,double x)const{
        if(!indices[j].bounds.empty()){int k=indices[j].lookup(x);if(k>=0&&std::abs(Z(x)-paths[j][k].center)<=paths[j][k].radius)return k;}
        for(size_t k=0;k<paths[j].size();++k)if(std::abs(Z(x)-paths[j][k].center)<=paths[j][k].radius)return int(k);
        return -1;
    }
    State basis(int j,double x)const{
        if((j<2&&std::abs(x)<=local[j].radius)||(j>1&&std::abs(x)>=local[j].radius))return local[j].value(x);
        int k=find_patch(j,x);if(k>=0)return paths[j][k].value(mode,x);
        Z start=seedx[j];State st=seeds[j];double distance=std::abs(start-x);
        for(const auto&p:paths[j])if(std::abs(p.center-x)<distance){start=p.center;st=p.value(mode,start);distance=std::abs(start-x);}
        // Query continuation is local and does not mutate the shared handle.
        // Its accepted patches use the same mandatory CR check.
        return continue_query(start,st,x);
    }
    State continue_query(Z x,State st,Z target)const{
        for(int n=0;n<100000;++n){if(std::abs(target-x)<=8*eps*std::max(1.,std::abs(target)))return st;
            Z dir=(target-x)/std::abs(target-x),h=dir*std::min(std::abs(target-x),.4*std::min(std::abs(x),std::abs(1.-x)));
            V a=ordinary(mode,x,st[0],st[1],order);bool accepted=false;State v{};
            for(int k=0;k<100;++k){v=horner(a,h);double tail=0,scale=std::max({std::abs(v[0]),std::abs(h*v[1]),std::abs(st[0]),eps*std::abs(st[1]),tiny});
                double power=std::pow(std::abs(h),order-3);
                for(int j=order-3;j<=order;++j){tail+=std::abs(a[j])*power*j;power*=std::abs(h);}
                if(std::isfinite(tail)&&tail<localtol*scale){Z z=x+h/2.+I*dir*std::min(std::abs(h)/16,1./(1+std::abs(mode.e*mode.k)+std::abs(mode.t)/std::abs(x+h/2.)));
                    if(check_poly_cr(a,x,z,horner(a,z-x)[1],std::abs(h)/4).pass){accepted=true;break;}}
                h/=2.;require(std::abs(h)>eps*std::max(std::abs(x),1.),"query continuation step underflow");}
            require(accepted,"query continuation failed CR");x+=h;st=v;
        }throw std::runtime_error("query continuation exceeded step limit");
    }
    State physical(int branch,double r,bool unit)const{
        require(std::isfinite(r)&&r>mode.rp,"r must be finite and outside horizon");
        double x=(mode.rp-r)/(2*mode.k);int j=branch?3:0,k=find_patch(j,x);State result;
        if(k>=0)result=paths[j][k].physical(mode,x);
        else if(branch==1&&-x>=local[3].radius)result=local[3].physical_infinity(mode,x);
        else if(branch==0&&-x>=std::max(local[2].radius,local[3].radius)){
            State a=local[2].physical_infinity(mode,x),b=local[3].physical_infinity(mode,x);
            result=plus(a,b,connection[0],connection[1]);
            if(std::abs(connection[0]*a[0])+std::abs(connection[1]*b[0])>50*std::abs(result[0]))result=toradial(mode,x,basis(0,x));
        }
        else if((branch==0&&x>=-1)||(branch==1&&x<=-1))result=toradial(mode,x,basis(j,x));
        else{
            int a=branch?0:2,b=branch?1:3,c=branch?2:0,d=branch?3:1;
            State u=basis(a,x),v=basis(b,x),state=plus(u,v,connection[c],connection[d]);
            if(std::abs(connection[c]*u[0])+std::abs(connection[d]*v[0])>50*std::abs(state[0]))state=basis(j,x);
            result=toradial(mode,x,state);
        }
        if(unit)for(Z &z:result)z/=norm[j];
        require(finite(result[0])&&finite(result[1])&&finite(result[2]),"nonfinite radial output");return result;
    }
    std::array<State,2> evaluate(double r,bool unit)const{
        require(std::isfinite(r)&&r>mode.rp,"r must be finite and outside horizon");
        double x=(mode.rp-r)/(2*mode.k);std::array<State,2>result;
        if(-x>=std::max(local[2].radius,local[3].radius)&&find_patch(0,x)<0&&find_patch(3,x)<0){
            auto factors=infinity_phases(mode,x);State a=local[2].physical_infinity_prefactor(mode,x,factors[0]),b=local[3].physical_infinity_prefactor(mode,x,factors[1]);
            result[0]=plus(a,b,connection[0],connection[1]);result[1]=b;
            if(std::abs(connection[0]*a[0])+std::abs(connection[1]*b[0])>50*std::abs(result[0][0]))result[0]=toradial(mode,x,basis(0,x));
            for(int branch=0;branch<2;++branch){if(unit)for(Z&z:result[branch])z/=norm[branch?3:0];for(Z z:result[branch])require(finite(z),"nonfinite radial output");}
            return result;
        }
        bool transformed=false,normal=false;std::array<Z,3>tr;double E=0,L=0,Lp=0;
        for(int b=0;b<2;++b){int j=b?3:0,k=find_patch(j,x);
            if(k<0){result[b]=physical(b,r,unit);continue;}
            const auto&p=paths[j][k];State v;
            if(p.w){
                if(!normal){double q=-(mode.s+1)/2.;E=std::exp(q*(std::log(-x)+std::log(1-x)));L=q*(1/x-1/(1-x));Lp=q*(-1/(x*x)-1/((1-x)*(1-x)));normal=true;}
                v=plus(wkb_value(*p.w,x-p.center,1),wkb_value(*p.w,x-p.center,-1),p.weights[0],p.weights[1]);
                result[b]={E*v[0],-E*(v[1]+L*v[0])/(2*mode.k),E*(v[2]+2*L*v[1]+(L*L+Lp)*v[0])/(4*mode.k*mode.k)};
            }else{
                if(!transformed){tr=transform(mode,x);transformed=true;}auto [F,lt,ltp]=tr;v=horner(p.coeff,x-p.center);
                result[b]={F*v[0],-F*(v[1]+lt*v[0])/(2*mode.k),F*(v[2]+2.*lt*v[1]+(lt*lt+ltp)*v[0])/(4*mode.k*mode.k)};
            }
            if(unit)for(Z&z:result[b])z/=norm[j];
            for(Z z:result[b])require(finite(z),"nonfinite radial output");
        }return result;
    }
    std::array<Z,6>amps(bool unit)const{
        std::array<Z,6>a{connection[0]*norm[2],connection[1]*norm[3],norm[0],connection[3]*norm[1],connection[2]*norm[0],norm[3]};
        if(unit){a[0]/=a[2];a[1]/=a[2];a[3]/=a[5];a[4]/=a[5];a[2]=a[5]=1.;}return a;
    }
};
void store(double*out,Z z){out[0]=z.real();out[1]=z.imag();}
const Solver& checked(const void*h){require(h,"null solver handle");return *static_cast<const Solver*>(h);}
template<class F> int guarded(F f){try{f();error.clear();return 0;}catch(const std::exception&e){error=e.what();return 1;}catch(...){error="unknown native exception";return 1;}}
#include "angular.inc"
}
extern "C" {
void *jh_create(int s,int l,int m,double a,double wr,double wi,double lr,double li,double tol,int order){
    try{auto*p=new Solver(s,l,m,a,Z(wr,wi),Z(lr,li),tol,order);error.clear();return p;}catch(const std::exception&e){error=e.what();return nullptr;}catch(...){error="unknown native exception";return nullptr;}
}
void jh_destroy(void*h){delete static_cast<Solver*>(h);}
const char *jh_last_error(){return error.c_str();}
const char *jh_version(){return "JiangHan C++ 0.2; independent Float64 Frobenius/asymptotic/Taylor/WKB; mandatory CR; native spectral angular LAPACK";}
int jh_eval(const void*h,double r,int unit,double*out){return guarded([&]{require(out,"null output");const auto&s=checked(h);require(unit==0||unit==1,"unit must be 0 or 1");auto v=s.evaluate(r,unit);for(int b=0;b<2;++b)for(int j=0;j<3;++j)store(out+6*b+2*j,v[b][j]);});}
int jh_eval_batch(const void*h,const double*r,size_t n,int unit,double*out){return guarded([&]{require((r&&out)||n==0,"null batch buffer");const auto&s=checked(h);require(unit==0||unit==1,"unit must be 0 or 1");for(size_t i=0;i<n;++i){auto v=s.evaluate(r[i],unit);for(int b=0;b<2;++b)for(int j=0;j<3;++j)store(out+12*i+6*b+2*j,v[b][j]);}});}
int jh_amplitudes(const void*h,int unit,double*out){return guarded([&]{require(out,"null output");require(unit==0||unit==1,"unit must be 0 or 1");auto a=checked(h).amps(unit);for(int j=0;j<6;++j){require(finite(a[j]),"nonfinite amplitude");store(out+2*j,a[j]);}});}
int jh_diagnostics(const void*h,double*out){return guarded([&]{require(out,"null output");auto&s=checked(h);out[0]=s.checks;out[1]=s.crmax;out[2]=s.crratio;out[3]=s.taylor;out[4]=s.wkb;out[5]=crtol;});}
int jh_separation_constant(int s,int l,int m,double cr,double ci,double tol,double*out){return guarded([&]{require(out,"null angular output");Z value=separation(s,l,m,Z(cr,ci),tol);require(finite(value),"nonfinite angular eigenvalue");store(out,value);});}
int jh_connections(const void*h,double*out){return guarded([&]{require(out,"null output");auto&s=checked(h);for(int j=0;j<4;++j)store(out+2*j,s.connection[j]);});}
int jh_connection_condition(const void*h,double*out){return guarded([&]{require(out,"null output");auto&s=checked(h);std::array<int,4>a{0,0,3,3},b{3,2,1,0};for(int j=0;j<4;++j){State x=s.matched[a[j]],y=s.matched[b[j]];Z t=x[0]*y[1],u=x[1]*y[0];out[j]=(std::abs(t)+std::abs(u))/std::max(std::abs(t-u),tiny);}});}
int jh_boundary_determinant(const void*h,double hr,double hi,double ir,double ii,double*out){return guarded([&]{require(out,"null output");auto&s=checked(h);Z rho_h(hr,hi),rho_i(ir,ii);require(finite(rho_h)&&finite(rho_i),"nonfinite boundary reflection");
    State left=plus(s.matched[0],s.matched[1],1./s.norm[0],rho_h/s.norm[1]),right=plus(s.matched[3],s.matched[2],1./s.norm[3],rho_i/s.norm[2]);
    auto&p=s.mode;Z factor=std::exp(-2.*I*p.k*p.e+(double(p.s+1)-I*p.t+I*p.e)*std::log(2.)),v=factor*(left[0]*right[1]-left[1]*right[0]);require(finite(v),"nonfinite boundary determinant");store(out,v);
});}
int jh_derivatives(const void*h,int branch,double r,int n,int unit,double*out){return guarded([&]{
    require(out,"null output");require(branch==0||branch==1,"branch must be 0 or 1");require(n>=0&&n<=100,"derivative order must be 0...100");require(unit==0||unit==1,"unit must be 0 or 1");
    auto&s=checked(h);State st=s.physical(branch,r,unit);if(n<=2){for(int j=0;j<=n;++j)store(out+2*j,st[j]);return;}
    const auto&p=s.mode;V D{p.a*p.a,-2.,1.},K{p.a*p.a*p.w-double(p.m)*p.a,0.,p.w};
    V A=shift(mul(D,D,4),r),B=shift(scale(mul({-1.,1.},D,3),double(2*(p.s+1))),r),
      C=shift(add(add(scale(mul({p.lambda,-4.*I*double(p.s)*p.w},D,4),-1.),mul(K,K,4)),scale(mul({-1.,1.},K,4),-2.*I*double(p.s))),r);
    V a(n+1);a[0]=st[0];a[1]=st[1];for(int i=0;i<=n-2;++i){Z v{};for(int j=1;j<=i&&j<int(A.size());++j)v+=A[j]*double((i-j+2)*(i-j+1))*a[i-j+2];for(int j=0;j<=i&&j<int(B.size());++j)v+=B[j]*double(i-j+1)*a[i-j+1];for(int j=0;j<=i&&j<int(C.size());++j)v+=C[j]*a[i-j];a[i+2]=-v/(A[0]*double((i+2)*(i+1)));}
    double f=1;for(int j=0;j<=n;++j){if(j)f*=j;Z v=f*a[j];require(finite(v),"higher derivative overflow");store(out+2*j,v);}
});}
}
