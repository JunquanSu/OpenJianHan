// Common native-process benchmark: identical C ABI calls for either library.
// Build: c++ -O3 -std=c++17 native/benchmark_driver.cpp -o native/build/benchmark_driver
#include "include/jianghan.h"
#include <dlfcn.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
struct Api {
    void* library;
    decltype(&jh_create) create;
    decltype(&jh_destroy) destroy;
    decltype(&jh_eval) eval;
    decltype(&jh_eval_batch) batch;
    decltype(&jh_diagnostics) diagnostics;
    decltype(&jh_separation_constant) angular;
    decltype(&jh_last_error) error;
    explicit Api(const char* path) {
        library=dlopen(path,RTLD_NOW|RTLD_LOCAL);
        if(!library) throw std::runtime_error(dlerror());
#define LOAD(field,name) field=reinterpret_cast<decltype(field)>(dlsym(library,name)); if(!field) throw std::runtime_error(name)
        LOAD(create,"jh_create"); LOAD(destroy,"jh_destroy"); LOAD(eval,"jh_eval");
        LOAD(batch,"jh_eval_batch"); LOAD(diagnostics,"jh_diagnostics"); LOAD(error,"jh_last_error");
        LOAD(angular,"jh_separation_constant");
#undef LOAD
    }
    void check(int status) { if(status) throw std::runtime_error(error()); }
};
std::vector<std::array<double,9>> modes(const char* path) {
    std::ifstream f(path);
    if(!f) throw std::runtime_error("cannot open modes CSV");
    std::vector<std::array<double,9>> rows;
    std::string line; std::getline(f,line);
    while(std::getline(f,line)) {
        std::stringstream ss(line); std::string x; std::array<double,9> row{};
        for(auto& value:row) { if(!std::getline(ss,x,',')) throw std::runtime_error("malformed CSV"); value=std::stod(x); }
        rows.push_back(row);
    }
    return rows;
}
int main(int argc,char**argv) {
    try {
        if(argc!=5) throw std::runtime_error("usage: benchmark_driver LIB BACKEND MODES_CSV SAMPLES");
        Api api(argv[1]); const int samples=std::stoi(argv[4]);
        if(samples<2) throw std::runtime_error("samples must be >=2");
        std::cout<<"backend,caller,operation,mode_id,a,omega_re,omega_im,n,samples,median_seconds,min_seconds,max_seconds,checksum,cr_checks,cr_ratio\n";
        std::cout<<std::setprecision(17);
        for(auto row:modes(argv[3])) {
            if(row[0]>20) continue; // 4 spins × 5 real frequencies; validation also tests complex.
            auto create=[&]() {
                void* h=api.create(int(row[1]),int(row[2]),int(row[3]),row[4],row[5],row[6],row[7],row[8],1e-13,40);
                if(!h) throw std::runtime_error(api.error());
                return h;
            };
            auto create_full=[&]() {
                std::array<double,2> lambda{};
                api.check(api.angular(int(row[1]),int(row[2]),int(row[3]),
                    row[4]*row[5],row[4]*row[6],2.3e-14,lambda.data()));
                void* fresh=api.create(int(row[1]),int(row[2]),int(row[3]),row[4],row[5],row[6],
                                      lambda[0],lambda[1],1e-13,40);
                if(!fresh) throw std::runtime_error(api.error());
                return fresh;
            };
            void* h=create();
            std::array<double,6> diag{}; api.check(api.diagnostics(h,diag.data()));
            if(!(diag[0]>4 && diag[2]<=1)) throw std::runtime_error("CR acceptance failed");
            const double rp=1+std::sqrt((1-row[4])*(1+row[4]));
            std::vector<double> rs(1000),out(12000);
            for(int i=0;i<1000;i++) rs[i]=2*rp+18*rp*i/999.;
            auto scalar=[&]() {
                double sum=0; std::array<double,12> v{};
                for(double r:rs) { api.check(api.eval(h,r,0,v.data())); for(double x:v) sum+=x; }
                return sum;
            };
            auto batch=[&]() {
                api.check(api.batch(h,rs.data(),rs.size(),0,out.data()));
                return std::accumulate(out.begin(),out.end(),0.);
            };
            const double s=scalar(),b=batch();
            if(!std::isfinite(s) || std::abs(s-b)>1e-12*std::max(1.,std::abs(s)))
                throw std::runtime_error("nonfinite or inconsistent benchmark outputs");
            api.destroy(create_full()); // warm angular eigensolver as well
            for(const std::string operation:{"init","init_full","scalar_1000","batch_1000"}) {
                std::vector<double> timings; double checksum=0;
                for(int i=0;i<samples;i++) {
                    const auto start=Clock::now(); void* fresh=nullptr; double value=0;
                    if(operation=="init") fresh=create();
                    else if(operation=="init_full") fresh=create_full();
                    else value=operation=="scalar_1000" ? scalar() : batch();
                    const auto end=Clock::now();
                    timings.push_back(std::chrono::duration<double>(end-start).count());
                    if(fresh) api.destroy(fresh);
                    checksum+=value;
                }
                std::sort(timings.begin(),timings.end());
                const double median=(timings[(samples-1)/2]+timings[samples/2])/2;
                std::cout<<argv[2]<<",native_c_abi,"<<operation<<","<<row[0]<<","<<row[4]<<","<<row[5]<<","<<row[6]<<","
                         <<(operation.rfind("init",0)==0 ? 0 : 1000)<<","<<samples<<","<<median<<","<<timings.front()<<","<<timings.back()
                         <<","<<checksum<<","<<diag[0]<<","<<diag[2]<<"\n"<<std::flush;
            }
            api.destroy(h);
        }
    } catch(const std::exception&e) { std::cerr<<e.what()<<"\n"; return 1; }
}
