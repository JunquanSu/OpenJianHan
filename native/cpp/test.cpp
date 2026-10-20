// Include the independent implementation to exercise internal CR negative tests.
#include "jianghan.cpp"
#include <iostream>
int main(){
    try{
        Z z(-1.2,.3);auto good=check_cr([](Z z){return z*z;},z,2.*z,.3);
        auto bad=check_cr([](Z z){return std::conj(z);},z,1.,.3);
        auto bad2=check_cr([](Z z){return Z(std::norm(z));},z,2.*z,.3);
        auto wrong=check_cr([](Z z){return std::exp(z);},z,0.,.3);
        require(good.pass&&!bad.pass&&!bad2.pass&&!wrong.pass,"CR independent positive/negative test failed");
        V poly{Z(1,2),Z(3,-1),Z(-2,1),Z(.1,-.2)};State pv=horner(poly,z);
        require(check_poly_cr(poly,0.,z,pv[1],.3).pass,"vectorized polynomial CR positive test failed");
        require(!check_poly_cr(poly,0.,z,pv[1]+1.,.3).pass,"vectorized polynomial CR wrong derivative test failed");
        // Published GSN reference: independent of Julia implementation.
        void*h=jh_create(-2,2,2,.7,.5,0,1.696609401635342,0,1e-13,40);require(h,jh_last_error());
        double out[12],amp[12],diag[6],higher[12];require(jh_eval(h,10,1,out)==0,jh_last_error());
        require(std::abs(Z(out[0],out[1])-Z(77.57508416835319,-429.40290952262677))<3e-7,"GSN Rin fixture mismatch");
        require(jh_amplitudes(h,1,amp)==0,jh_last_error());
        require(std::abs(Z(amp[0],amp[1])-Z(6.5365876612287765,-4.9412038970871555))<3e-8,"GSN Binc mismatch");
        require(jh_diagnostics(h,diag)==0&&diag[0]>4&&diag[2]<=1,"CR construction diagnostic mismatch");
        require(jh_derivatives(h,0,10,5,1,higher)==0,jh_last_error());
        for(int j=0;j<6;++j)require(std::abs(higher[j]-out[j])<1e-10*std::max(1.,std::abs(out[j])),"higher derivative recurrence mismatch");
        require(jh_eval(h,1,0,out)!=0,"outside horizon should fail");jh_destroy(h);
        require(!jh_create(-2,2,2,1,.5,0,2,0,1e-13,40),"extremal mode should fail");
        require(!jh_create(-2,2,2,.7,0,0,2,0,1e-13,40),"zero frequency should fail");
        std::cout<<"C++ independent CR, GSN fixture, derivative, and error tests passed.\n";
        return 0;
    }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
