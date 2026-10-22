// Diagnostic only: compare ordinary and wide Frobenius summation at an anchor.
#include "../native/cpp/detail/angular.hpp"
#include <boost/multiprecision/cpp_complex.hpp>
#include <iomanip>
#include <iostream>

using WideReal = boost::multiprecision::number<boost::multiprecision::cpp_bin_float<100>>;
using WideComplex = boost::multiprecision::number<
    boost::multiprecision::complex_adaptor<boost::multiprecision::cpp_bin_float<100>>,
    boost::multiprecision::et_off>;

int main(int argc, char **argv) {
    double wi = argc > 1 ? std::stod(argv[1]) : -30;
    Complex w(1e-8, wi);
    Complex lambda = compute_separation_constant(-2, 2, 2, .7 * w, 2.3e-14);
    WideComplex Iw(0, 1), ew = WideComplex(w.real(), w.imag()) * 2;
    WideReal aw(.7), kappa = sqrt((1 - aw) * (1 + aw));
    WideComplex tau = (ew - 2 * aw) / kappa;
    WideComplex b0 = 3 - Iw * (ew + tau);
    WideComplex b1 = -2 * (1 - Iw * ew * kappa - Iw * tau);
    WideComplex b2 = -2 * Iw * ew * kappa;
    WideComplex c0 = WideComplex(lambda.real(), lambda.imag()) - ew * ew + Iw * ew * kappa * 5 + 2 +
                     tau * (Iw + tau);
    WideComplex c1 = 2 * ew * kappa * (-3 * Iw + ew - tau);
    for (double xx : {-.4, -.6, -.8, -.9}) {
        WideComplex x(xx), prevprev = 0, prev = 1, sum = 1;
        WideReal absolute = 1;
        WideComplex power = 1;
        for (int n = 1; n <= 3000; ++n) {
            WideComplex u(n - 1);
            WideComplex coefficient =
                -((-u * (u - 1) + b1 * u + c0) * prev + (b2 * (u - 1) + c1) * prevprev) /
                (n * (n - 1 + b0));
            power *= x;
            WideComplex term = coefficient * power;
            sum += term;
            absolute += abs(term);
            prevprev = prev;
            prev = coefficient;
            if (n > 2 * abs(1 - b0) + 64 && abs(term) < abs(sum) * WideReal("1e-70")) {
                std::cout << std::setprecision(17) << wi << ',' << xx << ',' << n << ',' << abs(sum)
                          << ',' << absolute / abs(sum) << '\n';
                break;
            }
        }
    }
}
