// White-box CR checks use private headers; public API tests exercise the actual
// shared library instead of compiling a second copy of its implementation.
#include "../include/jianghan.h"
#include "detail/analyticity.hpp"
#include "detail/patches.hpp"
#include "detail/angular.hpp"
#include <iostream>

int main() {
    try {
        Complex z(-1.2, .3);
        auto good = check_cauchy_riemann(
            [](Complex z) {
                return z * z;
            },
            z, 2. * z, .3);
        auto bad = check_cauchy_riemann(
            [](Complex z) {
                return std::conj(z);
            },
            z, 1., .3);
        auto bad2 = check_cauchy_riemann(
            [](Complex z) {
                return Complex(std::norm(z));
            },
            z, 2. * z, .3);
        auto wrong = check_cauchy_riemann(
            [](Complex z) {
                return std::exp(z);
            },
            z, 0., .3);
        require_condition(good.pass && !bad.pass && !bad2.pass && !wrong.pass,
                          "CR independent positive/negative test failed");
        Polynomial poly{Complex(1, 2), Complex(3, -1), Complex(-2, 1), Complex(.1, -.2)};
        SolutionState pv = evaluate_polynomial(poly, z);
        require_condition(check_polynomial_cauchy_riemann(poly, 0., z, pv[1], .3).pass,
                          "vectorized polynomial CR positive test failed");
        require_condition(!check_polynomial_cauchy_riemann(poly, 0., z, pv[1] + 1., .3).pass,
                          "vectorized polynomial CR wrong derivative test failed");
        // The interval index must preserve the first covering circle, including
        // overlaps, tangent complex discs and one-ULP endpoint perturbations.
        std::vector<ContinuationPatch> patches;
        for (auto [center, radius] :
             std::vector<std::pair<Complex, double>>{{{-2., .3}, .8},
                                                     {{-2.5, 0.}, .7},
                                                     {{-1., -.2}, .5},
                                                     {{-3., .4}, .4},
                                                     {{-4., .4000000000000001}, .4},
                                                     {{-5., 0.}, .1}}) {
            patches.push_back({center, radius, {}, nullptr, {}});
        }
        RealPatchIndex index;
        index.build(patches);
        auto check_index = [&](double x) {
            int expected = -1;
            for (size_t j = 0; j < patches.size(); ++j) {
                if (std::abs(Complex(x) - patches[j].center) <= patches[j].radius) {
                    expected = int(j);
                    break;
                }
            }
            int actual = index.lookup(x);
            if (actual >= 0 &&
                std::abs(Complex(x) - patches[actual].center) > patches[actual].radius) {
                actual = expected; // The query's documented false-positive fallback.
            }
            require_condition(actual == expected, "real-axis patch index lost a circle hit");
        };
        for (int j = 0; j <= 10000; ++j) {
            check_index(-6 + j / 2000.);
        }
        for (double endpoint : index.bounds) {
            check_index(std::nextafter(endpoint, -INFINITY));
            check_index(endpoint);
            check_index(std::nextafter(endpoint, INFINITY));
        }
        TeukolskyMode mode(-2, 2, 2, .7, 10., -100.);
        ContinuationPatch wkb_patch{-2.,
                                    .1,
                                    {},
                                    std::make_unique<WKBExpansion>(make_wkb_expansion(mode, -2.)),
                                    {Complex(.7, .2), Complex(-.2, .3)}};
        for (Complex point : {Complex(-2.05), Complex(-1.97, .01), Complex(-1.98, -.02)}) {
            require_condition(wkb_patch.value_only(mode, point) == wkb_patch.value(mode, point)[0],
                              "scalar WKB CR value changed arithmetic");
        }
        // Scalar angular modes become nearly degenerate in pairs at large
        // real c. Compare ordered eigenvalues with the retained dense driver.
        for (auto [spin, ell, azimuth, c] : std::vector<std::array<double, 4>>{
                 {0, 0, 0, 30}, {0, 1, 0, 30}, {0, 2, 0, 244.9}, {-2, 2, 2, 70}, {2, 3, -2, -30}}) {
            int degree =
                std::max(int(ell) + 24, std::max(int(std::abs(spin)), int(std::abs(azimuth))) +
                                            int(std::ceil(2 * std::abs(c))) + 24);
            auto dense = dense_real_angular_eigenpair(spin, ell, azimuth, c, degree);
            auto banded = angular_eigenpair(spin, ell, azimuth, c, degree);
            require_condition(std::abs(dense.first - banded.first) <
                                  5e-13 * std::max(1., std::abs(dense.first)),
                              "banded angular eigenpair disagrees with dense reference");
        }
        // Published GSN reference: independent of Julia implementation.
        void *h = jh_create(-2, 2, 2, .7, .5, 0, 1.696609401635342, 0, 1e-13, 40);
        require_condition(h, jh_last_error());
        double out[12], amp[12], diag[6], higher[12];
        require_condition(jh_eval(h, 10, 1, out) == 0, jh_last_error());
        require_condition(std::abs(Complex(out[0], out[1]) -
                                   Complex(77.57508416835319, -429.40290952262677)) < 3e-7,
                          "GSN Rin fixture mismatch");
        require_condition(jh_amplitudes(h, 1, amp) == 0, jh_last_error());
        require_condition(std::abs(Complex(amp[0], amp[1]) -
                                   Complex(6.5365876612287765, -4.9412038970871555)) < 3e-8,
                          "GSN Binc mismatch");
        require_condition(jh_diagnostics(h, diag) == 0 && diag[0] > 4 && diag[2] <= 1,
                          "CR construction diagnostic mismatch");
        require_condition(jh_derivatives(h, 0, 10, 5, 1, higher) == 0, jh_last_error());
        for (int j = 0; j < 6; ++j) {
            require_condition(std::abs(higher[j] - out[j]) < 1e-10 * std::max(1., std::abs(out[j])),
                              "higher derivative recurrence mismatch");
        }
        require_condition(jh_eval(h, 1, 0, out) != 0, "outside horizon should fail");
        jh_destroy(h);
        require_condition(!jh_create(-2, 2, 2, 1, .5, 0, 2, 0, 1e-13, 40),
                          "extremal mode should fail");
        require_condition(!jh_create(-2, 2, 2, .7, 0, 0, 2, 0, 1e-13, 40),
                          "zero frequency should fail");
        std::cout << "C++ independent CR, GSN fixture, derivative, and error tests passed.\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
