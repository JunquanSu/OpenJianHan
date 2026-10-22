#include "../native/cpp/detail/lateral_continuation.hpp"
#include <iostream>

int main() {
    for (double wi : {-30., -10., -5., 5., 10., 30.}) {
        TeukolskyMode mode(-2, 2, 2, .7, Complex(1e-6, wi), 4.);
        for (int branch = 0; branch < 2; ++branch) {
            HorizonGerm germ(mode, branch, 1e-13);
            for (double x : {-.5, -.7, -.8, -.85}) {
                auto v = germ.value(x, false);
                double error = 0, absolute = 0, tail = 0, power = 1;
                for (size_t n = 0; n < germ.coefficients.size(); ++n) {
                    double weight = power * std::max(1., double(n * (n + 1)));
                    double term = std::abs(HorizonGerm::narrow(germ.coefficients[n])) * weight;
                    error += germ.coefficient_errors[n] * weight;
                    absolute += term;
                    if (n + 16 >= germ.coefficients.size()) {
                        tail += term;
                    }
                    power *= -x;
                }
                double fac =
                    std::abs(guarded_phase_prefactor(0., HorizonGerm::narrow(germ.rho), 0., x));
                double size =
                    std::max({std::abs(v[0]), std::abs(x * v[1]), std::abs(x * x * v[2])}) / fac;
                std::cout << wi << ',' << branch << ',' << x << ',' << error / size << ','
                          << tail / size << ',' << absolute / size << '\n';
            }
        }
    }
}
