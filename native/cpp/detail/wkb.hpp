#pragma once

// Local large-frequency expansion and both WKB basis evaluations.

#include "radial_equation.hpp"

// Private implementation: these definitions have translation-unit linkage.
namespace {

struct WKBExpansion {
    Complex beta;
    Polynomial eta, pref;
    std::array<Polynomial, 2> combined, lower;
};

// Normal-form equation X'' = f X. Expand f around the patch center, build the
// transport corrections, and retain orders 12 and 10 for an acceptance estimate.
// The caller also checks ODE residuals, CR and distance from turning points.
WKBExpansion make_wkb_expansion(const TeukolskyMode &p, Complex x) {
    constexpr int degree = 40, order = 12;
    Polynomial f = divide_polynomials(shift_polynomial(p.normal_numerator, x),
                                      shift_polynomial({0., 0., 1., -2., 1.}, x), degree);
    Complex beta = std::sqrt(f[0]);
    f = scale_polynomial(f, 1. / f[0]);
    Polynomial sq = power_series(f, .5, degree), isq = power_series(f, -.5, degree);
    Polynomial num = add_polynomials(
        scale_polynomial(multiply_polynomials(
                             f, differentiate_polynomial(differentiate_polynomial(f)), degree - 2),
                         4.),
        scale_polynomial(multiply_polynomials(differentiate_polynomial(f),
                                              differentiate_polynomial(f), degree - 2),
                         -5.));
    Polynomial phi = divide_polynomials(
                   num,
                   scale_polynomial(
                       multiply_polynomials(multiply_polynomials(f, f, degree), f, degree), 16.),
                   degree - 2),
               kernel = multiply_polynomials(phi, sq, degree - 2);
    WKBExpansion w{beta, integrate_polynomial(sq), power_series(f, -.25, degree), {}, {}};
    Polynomial a{1.};
    std::array<Complex, 2> fac{1., 1.};
    for (int n = 0; n <= order; ++n) {
        for (int j = 0; j < 2; ++j) {
            auto &combined = w.combined[j];
            combined.resize(std::max(combined.size(), a.size()));
            for (size_t k = 0; k < a.size(); ++k) {
                combined[k] += a[k] * fac[j];
            }
            if (n == order - 2) {
                // Up to this order the lower and full sums are identical.
                // Snapshot once, preserving every multiply/add and avoiding
                // repeated temporary scaled vectors and duplicate summation.
                w.lower[j] = combined;
            }
            fac[j] *= (j == 0 ? 1. : -1.) / beta;
        }
        if (n < order) {
            int N = degree - n - 1;
            a = add_polynomials(
                scale_polynomial(multiply_polynomials(differentiate_polynomial(a), isq, N), -.5),
                scale_polynomial(integrate_polynomial(multiply_polynomials(kernel, a, N - 1)), .5));
            if (int(a.size()) > N + 1) {
                a.resize(N + 1);
            }
        }
    }
    return w;
}

SolutionState evaluate_wkb_basis(const WKBExpansion &w, Complex z, int sign, bool lower = false) {
    auto [eta, deta, d2eta] = evaluate_polynomial(w.eta, z);
    auto [h, dh, d2h] = evaluate_polynomial(w.pref, z);
    auto [s, ds, d2s] =
        evaluate_polynomial(lower ? w.lower[sign == 1 ? 0 : 1] : w.combined[sign == 1 ? 0 : 1], z);
    Complex L = double(sign) * w.beta * deta, E = std::exp(double(sign) * w.beta * eta), y = h * s,
            d = dh * s + h * ds, d2 = d2h * s + 2. * dh * ds + h * d2s;
    return {E * y, E * (d + L * y),
            E * (d2 + 2. * L * d + (L * L + double(sign) * w.beta * d2eta) * y)};
}

Complex evaluate_wkb_basis_value(const WKBExpansion &w, Complex z, int sign) {
    Complex eta = evaluate_polynomial_value(w.eta, z), h = evaluate_polynomial_value(w.pref, z),
            s = evaluate_polynomial_value(w.combined[sign == 1 ? 0 : 1], z),
            E = std::exp(double(sign) * w.beta * eta), y = h * s;
    return E * y;
}

} // namespace
